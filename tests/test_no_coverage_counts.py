"""N_NO_COVERAGE with --min-covered: one verdict per position, also after removing samples.

Expected values are worked out by hand from the genotypes in each docstring.
"""

import pytest

from afquery import Database
from afquery.preprocess import run_preprocess

POS = 1000
HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=248956422>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n"
)


def _build(root, kit_alts):
    """One kit sample per entry of kit_alts (ALT carried as 0/1, or None) and one WGS."""
    beds = root / "beds"
    beds.mkdir()
    (beds / "kit.bed").write_text("chr1\t900\t1100\n")
    lines = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes"]
    samples = [(f"K{i}", "kit", alt) for i, alt in enumerate(kit_alts)] + [("W0", "WGS", None)]
    for name, tech, alt in samples:
        vcf = root / f"{name}.vcf"
        # Position 5000 is off target: it only keeps the VCF from being empty.
        body = f"chr1\t{POS}\t.\tG\t{alt}\t50\tPASS\t.\tGT:DP\t0/1:40\n" if alt else ""
        body += "chr1\t5000\t.\tG\tC\t50\tPASS\t.\tGT:DP\t0/1:40\n"
        vcf.write_text(HEADER.format(name) + body)
        lines.append(f"{name}\tfemale\t{tech}\t{vcf}\tx")
    manifest = root / "manifest.tsv"
    manifest.write_text("\n".join(lines) + "\n")
    db = root / "db"
    run_preprocess(
        manifest_path=str(manifest), output_dir=str(db), genome_build="GRCh38",
        bed_dir=str(beds), threads=1, build_threads=1, min_dp=20, min_covered=2,
    )
    return Database(str(db))


def _counts(db, **kwargs):
    return {
        r.variant.alt: (r.N_NO_COVERAGE, r.N_HOM_REF, r.AN)
        for r in db.query(chrom="chr1", pos=POS, **kwargs)
    }


@pytest.mark.parametrize("kit_alts, evidence, expected", [
    # 3 quality carriers < 4: the 2 non-carriers are uncovered for both alleles.
    # Without the pooling, allele T alone (1 carrier < min_covered) hid them.
    (["A", "A", "T", None, None], 4, {"A": (2, 1, 12), "T": (2, 1, 12)}),
    # Each allele alone is below min_covered, the position (2 carriers) is not.
    (["A", "T", None, None], 3, {"A": (2, 1, 10), "T": (2, 1, 10)}),
    # Enough evidence: nobody is uncovered.
    (["A", "T", None, None], 2, {"A": (0, 3, 10), "T": (0, 3, 10)}),
])
def test_every_allele_of_a_position_shares_the_count(tmp_path, kit_alts, evidence, expected):
    db = _build(tmp_path, kit_alts)
    assert _counts(db, min_quality_evidence=evidence) == expected


def test_removing_a_carrier_updates_min_covered(tmp_path):
    """Two carriers meet min_covered=2; without one of them the kit no longer does."""
    db = _build(tmp_path, ["A", "A", None, None])
    assert _counts(db) == {"A": (0, 3, 10)}
    db.remove_samples(["K0"])
    assert _counts(db) == {"A": (2, 1, 8)}
