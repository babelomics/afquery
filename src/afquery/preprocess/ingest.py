import logging
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import tqdm

import pyarrow as pa
import pyarrow.parquet as pq

from ..constants import MITO_CHROM, SEX_CHROMS, normalize_allele, normalize_chrom
from ..models import Sample
from ..ploidy import sample_ploidy

logger = logging.getLogger(__name__)

INGEST_SCHEMA = pa.schema([
    ("chrom",       pa.utf8()),
    ("pos",         pa.uint32()),
    ("ref",         pa.utf8()),
    ("alt",         pa.utf8()),
    ("gt_ac",       pa.uint8()),
    ("sample_id",   pa.uint32()),
    ("filter_pass", pa.bool_()),
    ("dp",          pa.int32()),    # FORMAT/DP — None when absent
    ("gq",          pa.int32()),    # FORMAT/GQ — None when absent
    ("qual",        pa.float32()),  # VCF QUAL — None when '.'
])

# ALT values that stand for "some other allele": an overlapping deletion, or any
# allele not listed (gVCF)
_PLACEHOLDER_ALTS = frozenset({"*", "<*>", "<NON_REF>"})


# Where some samples or all of them have a single copy
_HAPLOID_CHROMS = frozenset([*SEX_CHROMS, MITO_CHROM])


class IngestError(RuntimeError):
    pass


def _read_format_int(variant, field: str) -> int | None:
    """Read an integer FORMAT field for the (single) sample.

    Returns None when the field is absent, missing (cyvcf2 sentinel), or non-numeric.
    """
    try:
        arr = variant.format(field)
    except Exception:
        return None
    if arr is None:
        return None
    try:
        v = arr[0][0]
    except (IndexError, TypeError):
        return None
    if v is None:
        return None
    try:
        v_int = int(v)
    except (TypeError, ValueError):
        return None
    # cyvcf2 returns -2147483648 for missing integers
    if v_int < 0:
        return None
    return v_int


def _is_inconsistent(
    refs: list[str],
    alts: list[str],
    gt_acs: list[int],
    hets: list[bool],
    partials: list[bool],
    gt_sizes: list[int],
    not_carried: set[tuple[str, str]],
    ploidy: int,
    chrom: str,
) -> bool:
    """True if one sample's calls at a position give it no single usable genotype.

    Either they carry more alleles than it has, or a repeated record disagrees.

    A SNV and an indel that start at the same position can usually lie on the same
    chromosome: the indel changes what follows the base they share. So
    substitutions (ALT as long as REF) and indels are counted apart, and neither
    may exceed the ploidy. Comparing lengths is safe for untrimmed alleles too, as
    trimming shortens REF and ALT alike. Only lengths are compared: some of the
    pairs accepted do not fit on one chromosome as written, such as C>T with C>TT,
    where the second also replaces the shared base.

    In a diploid sample each kind has two copies at most. A haploid one carries a
    single allele of each, and on chrX outside the PARs and on chrY a call naming
    two different alleles cannot be read as a haploid genotype: neither two ALT
    alleles (1/2) nor REF and ALT (0/1, a heterozygous call in a male). A homozygous call
    (1/1) names one allele and is read as haploid, but not one of three copies or
    more, which no caller writes for a haploid or diploid sample. chrM is haploid
    too, but there a 0/1 call is heteroplasmy, a mix of mtDNA copies, and is
    inconsistent only next to another ALT allele, as in 1/2. ``hets`` flags the
    records whose GT names two different alleles, and ``partials`` those that carry
    the allele and have a missing one. A 1/2 may be split into 1/. and ./1, so two
    alleles are inconsistent in a haploid sample if any of their GTs is partial. In
    a diploid one they are the two copies of the 1/2. ``gt_sizes`` holds the ploidy
    of each GT: with three or more, as in 1/1/2, the alleles are on different
    chromosomes and all count together. Alleles are told apart by REF and ALT.

    A repeated record counts once if it agrees; if not, there is no telling which is
    right. In a diploid sample the copies of the allele must match (0/0, 0/1 and 1/1
    all differ), and in a haploid one whether it is carried. ``not_carried`` holds
    the alleles that some record lists and its complete genotype does not carry.
    Records of different ALTs never disagree, as in a split 1/2.
    """
    copies: dict[tuple[str, str], int] = {}
    disagree = False
    for ref, alt, ac in zip(refs, alts, gt_acs):
        if ac > 0:
            disagree |= copies.setdefault((ref, alt), ac) != ac
    if ploidy in (1, 2) and not not_carried.isdisjoint(copies):
        return True
    indels = [allele for allele in copies if len(allele[0]) != len(allele[1])]
    if ploidy == 1:
        if any(hets) and chrom != MITO_CHROM:
            return True
        if len(copies) > 1 and (any(hets) or any(partials)):
            return True
        return len(indels) > 1 or len(copies) - len(indels) > 1 or max(gt_acs, default=0) > 2
    if ploidy == 2:
        total = sum(copies.values())
        if disagree or total <= 2:
            return disagree
        n_indel = sum(copies[allele] for allele in indels)
        return n_indel > 2 or total - n_indel > 2 or max(gt_sizes) > 2
    return False  # no allele here (chrY in a female, or a chrY PAR): never eligible


def _usable_alts(variant) -> list[tuple[int, str]]:
    """Alleles of a record to ingest, as (allele number in GT, ALT).

    Placeholder alleles name no variant and are skipped. cyvcf2 types a record as a
    whole, and one of them next to an SNV (A>C,*) makes it neither SNP nor indel, so
    there each ALT is judged on its own. The same goes for records with SVTYPE, which
    cyvcf2 never types as indels: their SNVs are kept, and the rest are skipped.
    """
    alts = [(i, normalize_allele(alt)) for i, alt in enumerate(variant.ALT, 1)
            if alt not in _PLACEHOLDER_ALTS]
    if variant.is_snp or variant.is_indel:
        return alts
    if variant.is_sv:
        return [(i, alt) for i, alt in alts if len(variant.REF) == 1 and alt in ("A", "C", "G", "T")]
    return [(i, alt) for i, alt in alts if set(alt) <= set("ACGT")]


def ingest_sample(
    sample_id: int, vcf_path: str, tmp_dir: str, sex: str, genome_build: str,
) -> tuple[str, float, list[str]]:
    """Parse one VCF, write Parquet file.

    A position where the sample's calls carry more alleles than its ploidy
    allows (e.g. a 1/2 or a 0/1 call on chrX non-PAR in a male; SNVs and indels
    are counted apart), or a repeated record has different genotypes, has no
    usable genotype: all its calls there are recorded as failed.

    Returns (output_path, elapsed_seconds, positions recorded as failed for
    that reason, as "chrom:pos").
    """
    import cyvcf2  # local import for worker-safety

    t0 = time.monotonic()
    out_path = os.path.join(tmp_dir, f"sample_{sample_id}.parquet")

    chroms: list[str] = []
    positions: list[int] = []
    refs: list[str] = []
    alts: list[str] = []
    gt_acs: list[int] = []
    sample_ids: list[int] = []
    filter_passes: list[bool] = []
    dps: list[int | None] = []
    gqs: list[int | None] = []
    quals: list[float | None] = []
    # Per record: does the GT name two different alleles, does it have a missing one,
    # and how many has it in all? Read by the ploidy check only, not stored.
    hets: list[bool] = []
    partials: list[bool] = []
    gt_sizes: list[int] = []
    # Alleles of the current position with no copies in a complete genotype. A
    # hom-ref call has no row, and is only read to check repeated records.
    not_carried: set[tuple[str, str]] = set()
    inconsistent: list[str] = []

    # Rows of the current position, which are contiguous in a sorted VCF
    site: tuple[str, int] | None = None
    site_start = 0

    def close_site() -> None:
        # Most positions have one call, and one of an autosome cannot be inconsistent
        # by itself unless it has three copies
        n_calls = len(chroms) - site_start
        if n_calls == 0 or (n_calls == 1 and not not_carried and gt_acs[-1] <= 2
                            and site[0] not in _HAPLOID_CHROMS):
            return
        ploidy = sample_ploidy(site[0], site[1], sex, genome_build)
        if _is_inconsistent(
            refs[site_start:], alts[site_start:], gt_acs[site_start:],
            hets[site_start:], partials[site_start:], gt_sizes[site_start:],
            not_carried, ploidy, site[0],
        ):
            for i in range(site_start, len(filter_passes)):
                filter_passes[i] = False
            inconsistent.append(f"{site[0]}:{site[1]}")

    vcf = cyvcf2.VCF(vcf_path)
    for variant in vcf:
        usable = _usable_alts(variant)
        if not usable:
            continue

        gt = variant.genotypes[0]
        alleles = [a for a in gt[:-1] if a >= 0]
        het = len(set(alleles)) > 1
        complete = len(alleles) == len(gt) - 1

        chrom = normalize_chrom(variant.CHROM)
        pos = variant.POS
        if (chrom, pos) != site:
            close_site()
            site, site_start = (chrom, pos), len(chroms)
            not_carried.clear()
        ref = normalize_allele(variant.REF)
        # cyvcf2: FILTER is None for PASS/missing, string for others (e.g. "LowQual")
        fp = variant.FILTER is None or variant.FILTER == "PASS"

        # Quality fields (None when missing/absent)
        dp_val = _read_format_int(variant, "DP")
        gq_val = _read_format_int(variant, "GQ")
        qual_val = variant.QUAL  # float or None

        # Missing GT (./.) at a failed site: track as N_FAIL for all ALTs
        if not alleles:
            if not fp:
                for _num, alt_str in usable:
                    chroms.append(chrom)
                    positions.append(pos)
                    refs.append(ref)
                    alts.append(alt_str)
                    gt_acs.append(0)
                    hets.append(False)
                    partials.append(False)
                    gt_sizes.append(len(gt) - 1)
                    sample_ids.append(sample_id)
                    filter_passes.append(False)
                    dps.append(dp_val)
                    gqs.append(gq_val)
                    quals.append(qual_val)
            continue

        for alt_allele_num, alt_str in usable:
            ac = alleles.count(alt_allele_num)
            if ac == 0:
                if complete:
                    not_carried.add((ref, alt_str))
                continue

            chroms.append(chrom)
            positions.append(pos)
            refs.append(ref)
            alts.append(alt_str)
            gt_acs.append(ac)
            hets.append(het)
            partials.append(not complete)
            gt_sizes.append(len(gt) - 1)
            sample_ids.append(sample_id)
            filter_passes.append(fp)
            dps.append(dp_val)
            gqs.append(gq_val)
            quals.append(qual_val)

    close_site()
    vcf.close()

    table = pa.table(
        {
            "chrom":       pa.array(chroms,        type=pa.utf8()),
            "pos":         pa.array(positions,     type=pa.uint32()),
            "ref":         pa.array(refs,          type=pa.utf8()),
            "alt":         pa.array(alts,          type=pa.utf8()),
            "gt_ac":       pa.array(gt_acs,        type=pa.uint8()),
            "sample_id":   pa.array(sample_ids,    type=pa.uint32()),
            "filter_pass": pa.array(filter_passes, type=pa.bool_()),
            "dp":          pa.array(dps,           type=pa.int32()),
            "gq":          pa.array(gqs,           type=pa.int32()),
            "qual":        pa.array(quals,         type=pa.float32()),
        },
        schema=INGEST_SCHEMA,
    )

    # Whole or absent: a resumed run takes an existing file as done
    tmp_path = f"{out_path}.{os.getpid()}.tmp"
    pq.write_table(table, tmp_path)
    os.replace(tmp_path, out_path)
    elapsed = time.monotonic() - t0
    return out_path, elapsed, inconsistent


def _ingest_worker(args: tuple) -> tuple[str, float, list[str]]:
    return ingest_sample(*args)


def _warn_inconsistent(sample_name: str, positions: list[str]) -> None:
    shown = ", ".join(positions[:10])
    more = f" and {len(positions) - 10} more" if len(positions) > 10 else ""
    logger.warning(
        "[ingest] %s: %d position(s) with a genotype inconsistent with the sample's "
        "ploidy or with a repeated record, recorded as failed calls: %s%s",
        sample_name, len(positions), shown, more,
    )


def ingest_all(
    samples: list[Sample],
    vcf_paths: list[str],
    tmp_dir: str,
    genome_build: str,
    n_workers: int = 8,
    resume: bool = True,
) -> list[str]:
    """Parallel ingestion via ProcessPoolExecutor. Collects all errors before raising.

    Warns, per sample, about positions recorded as failed because the genotype
    exceeds the sample's ploidy or a repeated record disagrees. Samples skipped on
    resume were reported by the run that ingested them.
    """
    args_list = [
        (s.sample_id, vcf_paths[i], tmp_dir, s.sex, genome_build)
        for i, s in enumerate(samples)
    ]
    names = {s.sample_id: s.sample_name for s in samples}

    if resume:
        pending = []
        n_skip = 0
        for a in args_list:
            parquet_path = os.path.join(tmp_dir, f"sample_{a[0]}.parquet")
            if os.path.exists(parquet_path):
                n_skip += 1
            else:
                pending.append(a)
        if n_skip:
            logger.info("[ingest] Skipping %d already-ingested sample(s); ingesting %d remaining.",
                        n_skip, len(pending))
        args_list = pending

    if not args_list:
        logger.info("[ingest] All samples already ingested, nothing to do.")
        return []

    logger.info("[ingest] Ingesting %d VCF(s) with %d worker(s)...", len(args_list), n_workers)
    t0 = time.monotonic()

    results: list[str] = []
    errors: list[str] = []

    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        future_to_args = {
            executor.submit(_ingest_worker, args): args for args in args_list
        }
        with tqdm.tqdm(
            total=len(args_list),
            unit="VCF",
            desc="[ingest]",
            dynamic_ncols=True,
            disable=not sys.stderr.isatty(),
        ) as bar:
            for future in as_completed(future_to_args):
                args = future_to_args[future]
                try:
                    out_path, elapsed, inconsistent = future.result()
                    results.append(out_path)
                    if inconsistent:
                        _warn_inconsistent(names[args[0]], inconsistent)
                    bar.update(1)
                    logger.debug("  [ingest] sample_id=%d (%s) done in %.2fs",
                                 args[0], os.path.basename(args[1]), elapsed)
                except Exception as e:
                    errors.append(f"Sample {args[0]} ({args[1]}): {e}")

    logger.info("[ingest] Complete: %d ok, %d error(s) (%.1fs)",
                len(results), len(errors), time.monotonic() - t0)

    if errors:
        raise IngestError("VCF ingestion failed:\n" + "\n".join(errors))

    return results
