import logging
import os
import shutil
import stat
import warnings
from pyroaring import BitMap

from . import storage
from .bitmaps import deserialize
from .constants import normalize_allele, normalize_chrom
from .intervals import frequency_bounds
from .models import AfqueryWarning, SampleFilter
from .query import VariantStats

logger = logging.getLogger(__name__)

# Stats of an allele where nobody is eligible: no carriers and AN=0
_NO_STATS = VariantStats(AC=0, AN=0, N_HET=0, N_HOM_ALT=0, N_HEMI=0,
                         N_HOM_REF=0, N_FAIL=0, N_NO_COVERAGE=0, AC_REF=0)


def _format_floats(values) -> str:
    return ",".join("." if v is None else "%.10g" % v for v in values)


def _compute_chunk_annotations(
    db_path: str,
    chrom: str,
    bucket_id: int,
    records: list[tuple[int, str, list[str]]],
    sf: SampleFilter,
    ci: bool = False,
) -> tuple[dict[tuple[int, str, str], tuple[bool, VariantStats]], dict[tuple[int, int], tuple]]:
    """Compute per-variant stats as {(pos, ref, alt): (in_parquet, VariantStats)}.

    The second value holds the frequency bounds of each distinct (AC, AN) pair
    in the chunk, or is empty without ``ci``.

    No cyvcf2 dependency — safe to run in a subprocess worker.
    """
    from pathlib import Path
    from .query import QueryEngine, SiteEvidence

    engine = QueryEngine(db_path)
    if chrom not in engine._all_known_chroms:
        warnings.warn(
            f"Chromosome {chrom!r} has no data — variants on this chromosome will get AN=0.",
            AfqueryWarning, stacklevel=2,
        )
    sample_bm = engine._build_sample_bitmap(sf)

    unique_positions = list({pos for pos, _ref, _alts in records})

    pos_data = {pos: engine._compute_eligible(chrom, pos, sample_bm) for pos in unique_positions}

    valid_positions = [p for p in unique_positions if pos_data[p]]

    # Bitmap suffix length: 3 (legacy) or 5 (Phase 2)
    n_bitmap_cols = 5 if engine._has_coverage_data else 3
    variant_data: dict[tuple[int, str, str], tuple] = {}
    _db = Path(db_path)
    bucket_start = bucket_id * storage.BUCKET_SIZE
    bucket_end = (bucket_id + 1) * storage.BUCKET_SIZE - 1
    cols = ", ".join(engine._bitmap_cols(with_pos=True))

    if storage.chrom_layout(_db / "variants", chrom) == storage.PARTITIONED:
        parquet_file = storage.bucket_path(_db / "variants", chrom, bucket_id)
        if valid_positions and parquet_file.exists():
            con = storage.connect()
            placeholders = ", ".join("?" * len(valid_positions))
            rows = con.execute(
                f"SELECT {cols}"
                f" FROM read_parquet(?, hive_partitioning=false) WHERE pos IN ({placeholders})",
                [str(parquet_file), *valid_positions],
            ).fetchall()
            con.close()
            for row in rows:
                pos, ref, alt = row[0], row[1], row[2]
                variant_data[(pos, ref, alt)] = tuple(bytes(b) for b in row[3:3 + n_bitmap_cols])
    else:
        parquet_file = storage.flat_path(_db / "variants", chrom)
        if valid_positions and parquet_file.exists():
            con = storage.connect()
            rows = con.execute(
                f"SELECT {cols}"
                f" FROM read_parquet(?, hive_partitioning=false) WHERE pos BETWEEN ? AND ?",
                [str(parquet_file), bucket_start, bucket_end],
            ).fetchall()
            con.close()
            valid_pos_set = set(valid_positions)
            for row in rows:
                pos, ref, alt = row[0], row[1], row[2]
                if pos in valid_pos_set:
                    variant_data[(pos, ref, alt)] = tuple(bytes(b) for b in row[3:3 + n_bitmap_cols])

    unpacked = {key: engine._unpack_bitmaps(raw) for key, raw in variant_data.items()}
    stored_by_pos: dict[int, list[tuple]] = {}
    for (pos, _ref, _alt), bitmaps in unpacked.items():
        stored_by_pos.setdefault(pos, []).append(bitmaps)
    if sf.exclude_no_coverage:
        pos_data = engine._drop_uncovered_techs_by_pos(
            pos_data, [pos for pos, _ref, _alt in unpacked], list(unpacked.values()),
            sf.min_pass, sf.min_observed, sf.min_quality_evidence,
        )
    sites = {
        pos: engine._site_evidence(group) if len(group) > 1 else None
        for pos, group in stored_by_pos.items()
    }

    empty = BitMap()
    stored_empty = empty if engine._has_coverage_data else None
    no_carriers = (empty, empty, empty, stored_empty, stored_empty)
    no_evidence = SiteEvidence(empty, empty, empty, stored_empty)

    result: dict[tuple[int, str, str], tuple[bool, VariantStats]] = {}
    for pos, ref, alts in records:
        eligible = pos_data[pos]
        for alt in alts:
            key = (pos, ref, alt)
            if key in result:
                continue  # dedup
            if not eligible:
                result[key] = (False, _NO_STATS)
            elif key in unpacked:
                s = engine._variant_stats(
                    chrom, pos, eligible, unpacked[key], sites[pos],
                    sf.min_pass, sf.min_observed, sf.min_quality_evidence, sf.fail_as_ref,
                )
                result[key] = (True, s)
            else:
                # Allele not in Parquet: it has no carriers, and the rest of its
                # tallies come from whatever is stored at the position. With
                # nothing stored there is no coverage evidence at all.
                stored = stored_by_pos.get(pos)
                site = sites.get(pos) or (
                    engine._site_evidence(stored) if stored else no_evidence
                )
                s = engine._variant_stats(
                    chrom, pos, eligible, no_carriers, site,
                    sf.min_pass, sf.min_observed, sf.min_quality_evidence, sf.fail_as_ref,
                )
                result[key] = (False, s)

    bounds: dict[tuple[int, int], tuple] = {}
    if ci:
        pairs = {(s.AC, s.AN) for _, s in result.values()}
        bounds = {pair: frequency_bounds(*pair) for pair in pairs}
    return result, bounds


def _exact_floats(text: str, values) -> str:
    """The comma-separated floats of `text`, taken from `values` at full precision.

    The text marks which values are missing, and only its numbers are replaced. Nine
    significant digits identify any single precision number.
    """
    return ",".join(
        tok if tok == "." else "%.9g" % value for tok, value in zip(text.split(","), values)
    )


def _exact_record_line(variant, info_floats: set[str], format_floats: set[str]) -> str:
    """VCF line of a record that loses nothing when it is parsed again.

    htslib writes floats with 6 significant digits. Those of the named INFO and FORMAT
    fields, and QUAL, are written again from their binary value.
    """
    cols = str(variant).rstrip("\n").split("\t")
    if cols[5] != ".":
        cols[5] = "%.9g" % variant.QUAL
    if info_floats and cols[7] != ".":
        entries = cols[7].split(";")
        for i, entry in enumerate(entries):
            name, _, text = entry.partition("=")
            if name in info_floats and text:
                value = variant.INFO.get(name)
                values = value if isinstance(value, tuple) else (value,)
                entries[i] = f"{name}={_exact_floats(text, values)}"
        cols[7] = ";".join(entries)
    names = cols[8].split(":") if len(cols) > 8 else []
    if not format_floats.isdisjoint(names):
        samples = [col.split(":") for col in cols[9:]]
        for i, name in enumerate(names):
            if name in format_floats:
                for sample, values in zip(samples, variant.format(name)):
                    if i < len(sample):  # trailing fields may be left out
                        sample[i] = _exact_floats(sample[i], values)
        cols[9:] = [":".join(sample) for sample in samples]
    return "\t".join(cols)


def _check_output_is_not_input(input_vcf: str, output_vcf: str) -> None:
    """Raise if both paths are the same regular file, whatever way they name it.

    Opening the output empties it, so this must run before anything is opened.
    """
    try:
        source, target = os.stat(input_vcf), os.stat(output_vcf)
    except OSError:
        return  # one of them does not exist, or is not a path: nothing to overwrite
    if stat.S_ISREG(source.st_mode) and os.path.samestat(source, target):
        raise shutil.SameFileError(
            f"Input and output are the same file: {input_vcf} and {output_vcf}. "
            "Annotating would destroy the input. Write to another file."
        )


def annotate_vcf(
    engine,
    input_vcf: str,
    output_vcf: str,
    sf: SampleFilter,
    n_workers: int | None = None,
    ci: bool = False,
) -> dict:
    """Annotate a VCF with AFQUERY_* INFO fields: AC, AN, AF, AC_REF and the genotype counts.

    AFQUERY_AC_REF is a per-position value: the alleles in AN not taken by any
    allele stored in the database at the position, including alleles the
    record does not list.

    With ``ci``, AFQUERY_AF_CI_LOW, AFQUERY_AF_CI_HIGH and AFQUERY_FAF95 are added
    after them, computed from the AC and AN written for each alt allele. They
    assume independent alleles. FAF95 is 0 when AC <= 1, and is not equivalent to
    the grpmax FAF of gnomAD, which is computed per population. Like AF, they are
    missing (``.``) where AN is 0. Floats are written with 10 significant digits;
    htslib-based readers load them in single precision (relative error 6e-8), which
    is also how a BCF stores them. The output is BCF if its name ends in ``.bcf``.

    AFQUERY_* fields already in the input are removed, with their header lines, so
    that everything in the output comes from this call.

    Returns a summary dict: {"n_variants": int, "n_annotated": int, "n_uncovered": int}.

    Raises:
        shutil.SameFileError: if the output is the input file, also through a link.
            Nothing has been opened by then, so the input is intact.
    """
    _check_output_is_not_input(input_vcf, output_vcf)

    import cyvcf2
    from concurrent.futures import ProcessPoolExecutor, as_completed

    engine._warn_exclude_no_coverage(sf)
    excluded = (
        "; technologies without enough coverage evidence at the position are left out"
        if sf.exclude_no_coverage else ""
    )

    # Phase 1: collect all variants per (chrom, bucket_id)
    work_order: list[tuple[str, int]] = []
    variant_buffers: dict[tuple[str, int], list] = {}
    query_buffers: dict[tuple[str, int], list[tuple[int, str, list[str]]]] = {}

    fields: list[dict[str, str]] = []
    fields.append({
        "ID": "AFQUERY_AC", "Number": "A", "Type": "Integer",
        "Description": "Allele count in eligible samples",
    })
    fields.append({
        "ID": "AFQUERY_AN", "Number": "1", "Type": "Integer",
        "Description": (
            "Allele number in eligible samples, counting samples with a failed "
            "call at the position as hom-ref" if sf.fail_as_ref else
            "Allele number in eligible samples, excluding samples with a failed "
            "call at the position"
        ) + excluded,
    })
    fields.append({
        "ID": "AFQUERY_AF", "Number": "A", "Type": "Float",
        "Description": "Allele frequency in eligible samples",
    })
    fields.append({
        "ID": "AFQUERY_AC_REF", "Number": "1", "Type": "Integer",
        "Description": "Reference allele count at the position in eligible samples: "
                       "alleles in AFQUERY_AN not taken by any alt allele stored "
                       "at the position, including alleles not listed in this record",
    })
    fields.append({
        "ID": "AFQUERY_N_HET", "Number": "A", "Type": "Integer",
        "Description": "Count of heterozygous eligible samples (diploid genotypes) "
                       "per alt allele",
    })
    fields.append({
        "ID": "AFQUERY_N_HOM_ALT", "Number": "A", "Type": "Integer",
        "Description": "Count of homozygous alt eligible samples (diploid genotypes) "
                       "per alt allele; on chrM, every carrier",
    })
    fields.append({
        "ID": "AFQUERY_N_HEMI", "Number": "A", "Type": "Integer",
        "Description": "Count of hemizygous eligible samples per alt allele: males "
                       "carrying it on chrX outside the PARs or on chrY",
    })
    fields.append({
        "ID": "AFQUERY_N_HOM_REF", "Number": "A", "Type": "Integer",
        "Description": "Count of eligible samples carrying only the reference allele "
                       "per alt allele (homozygous, or hemizygous where haploid), "
                       "excluding carriers of other alt alleles at the position",
    })
    fields.append({
        "ID": "AFQUERY_N_FAIL", "Number": "1", "Type": "Integer",
        "Description": "Eligible samples with a failed call (FILTER!=PASS, a genotype "
                       "inconsistent with ploidy, or a variant repeated with different "
                       "genotypes) for any allele at the position",
    })
    fields.append({
        "ID": "AFQUERY_N_NO_COVERAGE", "Number": "A", "Type": "Integer",
        "Description": "Count of eligible samples whose tech lacks evidence at this "
                       "position (excluded from N_HOM_REF) per alt allele",
    })
    if ci:
        for bound in ("LOW", "HIGH"):
            fields.append({
                "ID": f"AFQUERY_AF_CI_{bound}", "Number": "A", "Type": "Float",
                "Description": f"{'Lower' if bound == 'LOW' else 'Upper'} bound of the 95% "
                               "Clopper-Pearson confidence interval of AFQUERY_AF, "
                               "assuming independent alleles",
            })
        fields.append({
            "ID": "AFQUERY_FAF95", "Number": "A", "Type": "Float",
            "Description": "Filtering allele frequency at 95% confidence over the eligible "
                           "samples as one group, assuming independent alleles; 0 if "
                           "AFQUERY_AC is 0 or 1. Not equivalent to the gnomAD grpmax FAF, "
                           "which is computed per population",
        })

    vcf = cyvcf2.VCF(input_vcf)
    # Fields of an earlier annotation: none may survive next to the new AC and AN
    stale = [h["ID"] for h in vcf.header_iter()
             if h.type == "INFO" and h["ID"].startswith("AFQUERY_")]
    for field in fields:
        vcf.add_info_to_header(field)
    writer = cyvcf2.Writer(output_vcf, vcf)
    if stale:
        # A header line cannot be redefined, and the old description may state other
        # options. Only the writer drops the lines: reading the records needs them.
        for name in stale:
            writer.remove_header(name)
        for field in fields:
            writer.add_info_to_header(field)

    # cyvcf2 can only set per-allele fields as text. That is all a VCF needs, but a BCF
    # stores the type, so its records are parsed again from their VCF line.
    is_bcf = str(output_vcf).endswith((".bcf", ".bcf.gz"))
    # Floats of the input. Ours are set as text, with all their digits
    info_floats, format_floats = (
        {h["ID"] for h in vcf.header_iter()
         if h.type == kind and h["Type"] == "Float" and not h["ID"].startswith("AFQUERY_")}
        for kind in ("INFO", "FORMAT")
    )

    def write(variant) -> None:
        if is_bcf:
            variant = writer.variant_from_string(
                _exact_record_line(variant, info_floats, format_floats))
        writer.write_record(variant)

    contigs: set[str] = set()
    for variant in vcf:
        contigs.add(variant.CHROM)
        norm = normalize_chrom(variant.CHROM)
        bucket = storage.bucket_id(variant.POS)
        key = (norm, bucket)
        if key not in variant_buffers:
            work_order.append(key)
            variant_buffers[key] = []
            query_buffers[key] = []
        variant_buffers[key].append(variant)
        query_buffers[key].append((variant.POS, normalize_allele(variant.REF),
                                   [normalize_allele(alt) for alt in variant.ALT]))

    if is_bcf:
        # A BCF record names its contig by its position in the header, so all must be there
        declared = {h["ID"] for h in writer.header_iter() if h.type == "CONTIG"}
        for name in sorted(contigs - declared):
            writer.add_to_header(f"##contig=<ID={name}>")

    n_variants = sum(len(v) for v in variant_buffers.values())
    logger.info("[annotate] Loaded %d variant(s) in %d chunk(s) from %s",
                n_variants, len(work_order), os.path.basename(input_vcf))

    # Phase 2: parallel compute
    db_path = str(engine._db)
    n_units = len(work_order)
    if n_workers is None:
        effective = max(1, min(os.cpu_count() or 1, n_units)) if n_units > 0 else 1
    else:
        effective = max(1, min(n_workers, n_units)) if n_units > 0 else 1

    logger.debug("[annotate] Using %d worker(s) for %d chunk(s).", effective, len(work_order))

    unit_annotations: dict[tuple[str, int], tuple[dict, dict]] = {}
    if effective == 1:
        for chrom, bucket in work_order:
            unit_annotations[(chrom, bucket)] = _compute_chunk_annotations(
                db_path, chrom, bucket, query_buffers[(chrom, bucket)], sf, ci,
            )
            logger.debug("  [annotate] chunk %s/bucket_%d: done", chrom, bucket)
    else:
        with ProcessPoolExecutor(max_workers=effective) as executor:
            futures = {
                executor.submit(
                    _compute_chunk_annotations,
                    db_path, chrom, bucket, query_buffers[(chrom, bucket)], sf, ci,
                ): (chrom, bucket)
                for chrom, bucket in work_order
            }
            for future in as_completed(futures):
                chrom, bucket = futures[future]
                unit_annotations[(chrom, bucket)] = future.result()
                logger.debug("  [annotate] chunk %s/bucket_%d: done", chrom, bucket)

    # Phase 3: write annotated records in VCF input order
    stats = {"n_variants": 0, "n_annotated": 0, "n_uncovered": 0}
    for (chrom, bucket) in work_order:
        ann, bounds = unit_annotations[(chrom, bucket)]
        for variant in variant_buffers[(chrom, bucket)]:
            pos = variant.POS
            stats["n_variants"] += 1
            # By name and not from ``stale``: the header may not declare them all
            for name in [k for k, _ in variant.INFO if k.startswith("AFQUERY_")]:
                del variant.INFO[name]

            # AN, N_FAIL and AC_REF are per position, so every alt's entry holds the
            # same values. AN is 0 with N_FAIL 0 only when no sample is eligible.
            AN = N_FAIL = AC_REF = 0
            ref = normalize_allele(variant.REF)
            if variant.ALT:
                _, site_stats = ann.get((pos, ref, normalize_allele(variant.ALT[0])), (False, _NO_STATS))
                AN, N_FAIL, AC_REF = site_stats.AN, site_stats.N_FAIL, site_stats.AC_REF

            if AN == 0 and N_FAIL == 0:
                stats["n_uncovered"] += 1
                variant.INFO["AFQUERY_AN"] = 0
                write(variant)
                continue

            ac_list = []
            af_list = []
            n_het_list = []
            n_hom_alt_list = []
            n_hemi_list = []
            n_hom_ref_list = []
            n_no_cov_list = []
            any_found = False

            for alt in variant.ALT:
                key = (pos, ref, normalize_allele(alt))
                in_parquet, s = ann.get(key, (False, _NO_STATS._replace(AN=AN)))
                if in_parquet:
                    any_found = True
                ac_list.append(s.AC)
                af_list.append(s.AC / AN if AN > 0 else None)
                n_het_list.append(s.N_HET)
                n_hom_alt_list.append(s.N_HOM_ALT)
                n_hemi_list.append(s.N_HEMI)
                n_hom_ref_list.append(s.N_HOM_REF)
                n_no_cov_list.append(s.N_NO_COVERAGE)

            # cyvcf2 Number=A fields must be set as comma-separated strings
            variant.INFO["AFQUERY_AC"] = ",".join(str(v) for v in ac_list)
            variant.INFO["AFQUERY_AN"] = AN
            variant.INFO["AFQUERY_AF"] = _format_floats(af_list)
            variant.INFO["AFQUERY_AC_REF"] = AC_REF
            variant.INFO["AFQUERY_N_HET"] = ",".join(str(v) for v in n_het_list)
            variant.INFO["AFQUERY_N_HOM_ALT"] = ",".join(str(v) for v in n_hom_alt_list)
            variant.INFO["AFQUERY_N_HEMI"] = ",".join(str(v) for v in n_hemi_list)
            variant.INFO["AFQUERY_N_HOM_REF"] = ",".join(str(v) for v in n_hom_ref_list)
            variant.INFO["AFQUERY_N_FAIL"] = N_FAIL
            variant.INFO["AFQUERY_N_NO_COVERAGE"] = ",".join(str(v) for v in n_no_cov_list)
            if ci:
                per_alt = [bounds[(ac, AN)] for ac in ac_list]
                for name, values in zip(("AF_CI_LOW", "AF_CI_HIGH", "FAF95"), zip(*per_alt)):
                    variant.INFO[f"AFQUERY_{name}"] = _format_floats(values)
            if any_found:
                stats["n_annotated"] += 1
            write(variant)

    writer.close()
    vcf.close()

    logger.info("[annotate] Complete: %d annotated, %d uncovered, %d total.",
                stats["n_annotated"], stats["n_uncovered"], stats["n_variants"])

    return stats
