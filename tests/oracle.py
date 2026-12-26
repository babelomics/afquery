"""An independent reimplementation of what a query is supposed to return.

This module deliberately imports nothing from afquery. It reads the same raw
inputs the database was built from — VCF text, BED text, the manifest TSV — and
works out the expected counts from first principles. Reusing the code under test
to predict its own output would only assert that the code is self-consistent,
which is exactly what the existing suite already did while add-samples was
silently dropping samples on the floor.

The coverage half is the half that matters. AC, N_HET, N_HOM_ALT and N_HEMI come
from the VCFs, but AN, N_HOM_REF and N_NO_COVERAGE come from capture-BED coverage
crossed with sex-dependent ploidy, and every silent counting bug this project
has had lived on that side.
"""

from __future__ import annotations

from pathlib import Path

# PAR coordinates, 1-based inclusive, written out here rather than imported.
PAR = {
    "GRCh37": {
        "chrX": [(60_001, 2_699_520), (154_931_044, 155_260_560)],
        "chrY": [(10_001, 2_649_520), (59_034_050, 59_363_566)],
    },
    "GRCh38": {
        "chrX": [(10_001, 2_781_479), (155_701_383, 156_030_895)],
        "chrY": [(10_001, 2_781_479), (56_887_903, 57_217_415)],
    },
}


def _canon(chrom: str) -> str:
    """Fold the naming conventions a BED or VCF may use onto one spelling."""
    c = chrom.strip()
    if c[:3].lower() == "chr":
        c = c[3:]
    if c.upper() in ("M", "MT"):
        return "chrM"
    if c.upper() in ("X", "Y"):
        return "chr" + c.upper()
    return "chr" + c


class Cohort:
    """Samples, their genotypes and their capture regions, read from raw files."""

    def __init__(self, manifest_path, bed_dir=None, genome_build="GRCh37"):
        self.genome_build = genome_build
        self.samples: list[str] = []
        self.sex: dict[str, str] = {}
        self.tech: dict[str, str] = {}
        self.phenotypes: dict[str, list[str]] = {}
        # (chrom, pos, ref, alt) -> {sample: "het" | "hom" | "fail"}
        self.calls: dict[tuple[str, int, str, str], dict[str, str]] = {}
        # (chrom, pos, sample) where a record's GT names two different alleles
        self.het_gt: set[tuple[str, int, str]] = set()
        # (chrom, pos, sample) where a record carries an ALT and a missing allele
        self.partial_gt: set[tuple[str, int, str]] = set()
        # tech -> list of (chrom, start_1based, end_1based); None means whole genome
        self.regions: dict[str, list[tuple[str, int, int]] | None] = {}

        manifest_path = Path(manifest_path)
        base = manifest_path.parent
        rows = _read_tsv(manifest_path)
        for row in rows:
            name = row["sample_name"]
            self.samples.append(name)
            self.sex[name] = row["sex"]
            self.tech[name] = row["tech_name"]
            self.phenotypes[name] = [
                c.strip() for c in row.get("phenotype_codes", "").split(",") if c.strip()
            ]
            vcf = Path(row["vcf_path"])
            if not vcf.is_absolute():
                vcf = base / vcf
            self._read_vcf(vcf, name)
            self._fail_beyond_ploidy(name)

        for tech in set(self.tech.values()):
            bed = None if bed_dir is None else Path(bed_dir) / f"{tech}.bed"
            if bed is not None and bed.exists():
                self.regions[tech] = _read_bed(bed)
            else:
                self.regions[tech] = None  # no BED: covered everywhere

    def _read_vcf(self, path: Path, sample: str) -> None:
        for line in Path(path).read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            chrom, pos, ref, alt, filt, fmt, call = (
                _canon(f[0]), int(f[1]), f[3], f[4], f[6], f[8], f[9]
            )
            gt = call.split(":")[fmt.split(":").index("GT")]
            alleles = [a for a in gt.replace("|", "/").split("/") if a != "."]
            passed = filt in ("PASS", ".", "")
            for i, one_alt in enumerate(alt.split(","), start=1):
                if one_alt == "*":
                    continue
                n = alleles.count(str(i))
                key = (chrom, pos, ref, one_alt)
                if n > 0 and len(set(alleles)) > 1:
                    self.het_gt.add((chrom, pos, sample))
                if n > 0 and "." in gt.replace("|", "/").split("/"):
                    self.partial_gt.add((chrom, pos, sample))
                if not passed and not alleles:
                    self.calls.setdefault(key, {})[sample] = "fail"
                elif n == 0:
                    continue
                elif not passed:
                    self.calls.setdefault(key, {})[sample] = "fail"
                else:
                    self.calls.setdefault(key, {})[sample] = "hom" if n >= 2 else "het"

    def _fail_beyond_ploidy(self, sample: str) -> None:
        """A position where the sample's calls carry more alleles than its
        ploidy allows has no usable genotype: all its calls there fail.

        A SNV and an indel starting at one position can usually share a chromosome, so
        ALTs as long as their REF and the rest are counted apart, each up to the
        ploidy. Not in a haploid sample if a GT has a missing allele: it may be a
        split 1/2, written 1/. and ./1.

        A haploid sample has one allele, so on chrX non-PAR and chrY a call
        naming two different alleles (1/2, or 0/1 in a male) fails. On chrM a
        0/1 call is heteroplasmy and counts as a carrier; it fails there next to
        another ALT allele."""
        by_site: dict[tuple[str, int], list[tuple[str, int, str, str]]] = {}
        for key, site_calls in self.calls.items():
            if sample in site_calls:
                by_site.setdefault(key[:2], []).append(key)
        for (chrom, pos), keys in by_site.items():
            states = [self.calls[k][sample] for k in keys]
            carried = [k for k, st in zip(keys, states) if st in ("het", "hom")]
            if not self.has_locus(sample, chrom, pos):
                continue
            same_length = [k for k in carried if len(k[2]) == len(k[3])]
            indels = [k for k in carried if len(k[2]) != len(k[3])]
            if self.is_haploid(sample, chrom, pos):
                over = len(same_length) > 1 or len(indels) > 1 or (
                    len(carried) > 1 and (chrom, pos, sample) in self.partial_gt
                ) or (
                    (chrom != "chrM" or len(carried) > 1)
                    and (chrom, pos, sample) in self.het_gt
                )
            else:
                over = any(
                    sum(2 if self.calls[k][sample] == "hom" else 1 for k in kind) > 2
                    for kind in (same_length, indels)
                )
            if over:
                for k in keys:
                    self.calls[k][sample] = "fail"

    def covers(self, sample: str, chrom: str, pos: int) -> bool:
        regions = self.regions[self.tech[sample]]
        if regions is None:
            return True
        return any(c == chrom and start <= pos <= end for c, start, end in regions)

    def has_locus(self, sample: str, chrom: str, pos: int) -> bool:
        """Whether the sample carries any allele of this position that is counted
        here. A female has no chrY; and the chrY PARs are the same sequence as the
        chrX PARs, so PAR variants are counted once, at their chrX coordinates."""
        if chrom == "chrY":
            return self.sex[sample] == "male" and not self._in_par(chrom, pos)
        return True

    def is_haploid(self, sample: str, chrom: str, pos: int) -> bool:
        if chrom == "chrM":
            return True
        if chrom == "chrY":
            return True
        if chrom == "chrX" and not self._in_par(chrom, pos):
            return self.sex[sample] == "male"
        return False

    def _in_par(self, chrom: str, pos: int) -> bool:
        return any(s <= pos <= e for s, e in PAR[self.genome_build].get(chrom, []))

    def eligible(self, chrom: str, pos: int, samples=None) -> list[str]:
        pool = self.samples if samples is None else samples
        out = []
        for s in pool:
            if not self.covers(s, chrom, pos):
                continue
            # No allele counted here (chrY in a female, or a chrY PAR): not eligible
            if not self.has_locus(s, chrom, pos):
                continue
            out.append(s)
        return out

    def expect(self, chrom, pos, ref, alt, samples=None, fail_as_ref=False) -> dict:
        """Expected query counts for one variant.

        fail_as_ref counts samples with a failed call as hom-ref in AN.
        """
        elig = self.eligible(chrom, pos, samples)
        site = {
            (r, a): site_calls
            for (c, p, r, a), site_calls in self.calls.items()
            if c == chrom and p == pos
        }
        calls = site.get((ref, alt), {})
        # A failed call for any allele at the position leaves the sample's
        # genotype there unknown: it is out of AC and AN for every allele.
        site_fail = {
            s for site_calls in site.values()
            for s, state in site_calls.items() if state == "fail"
        }

        AN = 0
        AC = 0
        ac_ref = 0
        n_het = n_hom_alt = n_hemi = n_fail = 0
        for s in elig:
            haploid = self.is_haploid(s, chrom, pos)
            ploidy = 1 if haploid else 2
            if s in site_fail:
                n_fail += 1
                if fail_as_ref:
                    AN += ploidy
                    ac_ref += ploidy
                continue
            AN += ploidy
            # Reference copies are the sample's alleles not taken by any ALT
            # stored at the position, whatever its REF. A haploid sample has
            # one allele, taken by whichever ALT it carries. A SNV and an indel
            # can take the same one, so there may be more copies than alleles.
            carried = [st for st in (c.get(s) for c in site.values()) if st in ("het", "hom")]
            if haploid:
                ac_ref += max(0, ploidy - len(carried))
            else:
                ac_ref += max(0, ploidy - sum(2 if st == "hom" else 1 for st in carried))
            state = calls.get(s)
            if state not in ("het", "hom"):
                continue
            if haploid:
                # One copy whatever the GT says. A male on chrX non-PAR or chrY
                # is hemizygous; chrM is a multi-copy genome with no recorded
                # heteroplasmy, and its carriers count as homozygous alt.
                AC += 1
                if chrom == "chrM":
                    n_hom_alt += 1
                else:
                    n_hemi += 1
            elif state == "het":
                AC += 1
                n_het += 1
            else:
                AC += 2
                n_hom_alt += 1

        # A sample carrying only another allele at this position is not hom-ref
        # for this one: at a multi-allelic site the tallies do not add up to
        # n_eligible.
        n_other = sum(
            1 for s in elig
            if s not in site_fail and s not in calls and any(
                s in other_calls
                for key, other_calls in site.items() if key != (ref, alt)
            )
        )

        return {
            "AC": AC,
            "AN": AN,
            "AC_REF": ac_ref,
            "N_HET": n_het,
            "N_HOM_ALT": n_hom_alt,
            "N_HEMI": n_hemi,
            "N_FAIL": n_fail,
            "N_HOM_REF": len(elig) - n_het - n_hom_alt - n_hemi - n_fail - n_other,
            "n_eligible": len(elig),
        }

    def variants(self) -> list[tuple[str, int, str, str]]:
        return sorted(self.calls)

    def with_phenotype(self, code: str) -> list[str]:
        return [s for s in self.samples if code in self.phenotypes[s]]


def _read_tsv(path: Path) -> list[dict]:
    lines = [ln for ln in Path(path).read_text().splitlines() if ln.strip()]
    header = lines[0].split("\t")
    return [dict(zip(header, ln.split("\t"))) for ln in lines[1:]]


def _read_bed(path: Path) -> list[tuple[str, int, int]]:
    """BED is 0-based half-open; convert to 1-based inclusive."""
    out = []
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.split("\t")
        out.append((_canon(f[0]), int(f[1]) + 1, int(f[2])))
    return out
