"""A placeholder ALT (*, <*>, <NON_REF>) must not hide the other alleles of its record.

Expected values are worked out by hand from the genotypes.
"""

import pyarrow.parquet as pq
import pytest

from afquery import Database
from afquery.preprocess import run_preprocess
from afquery.preprocess.ingest import ingest_sample

HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FILTER=<ID=LowQual,Description="Low quality">\n'
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
    "##contig=<ID=chr1,length=248956422>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n"
)


def _query(root, record):
    """AC, AN and N_FAIL by allele for one WGS sample with `record` and one 0/1 for A>C."""
    ref, alt, gt, filt, info = record
    vcfs = {
        "S1": f"chr1\t1000\t.\t{ref}\t{alt}\t50\t{filt}\t{info}\tGT\t{gt}\n",
        "S2": "chr1\t1000\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
    }
    lines = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes"]
    for name, body in vcfs.items():
        path = root / f"{name}.vcf"
        path.write_text(HEADER.format(name) + body)
        lines.append(f"{name}\tfemale\tWGS\t{path}\tx")
    manifest = root / "manifest.tsv"
    manifest.write_text("\n".join(lines) + "\n")
    run_preprocess(
        manifest_path=str(manifest), output_dir=str(root / "db"), genome_build="GRCh38",
        threads=1, build_threads=1,
    )
    results = Database(str(root / "db")).query(chrom="chr1", pos=1000)
    return {(r.variant.ref, r.variant.alt): (r.AC, r.AN, r.N_FAIL) for r in results}


@pytest.mark.parametrize("placeholder", ["*", "<*>", "<NON_REF>"])
@pytest.mark.parametrize("ref, alts, gt, filt, expected", [
    # SNV next to a placeholder, in either order
    ("A", "C,{}", "0/1", "PASS", {("A", "C"): (2, 4, 0)}),
    ("A", "C,{}", "1/2", "PASS", {("A", "C"): (2, 4, 0)}),
    ("A", "C,{}", "1/1", "PASS", {("A", "C"): (3, 4, 0)}),
    ("A", "{},C", "0/2", "PASS", {("A", "C"): (2, 4, 0)}),
    # Two SNVs and a placeholder
    ("A", "C,G,{}", "1/2", "PASS", {("A", "C"): (2, 4, 0), ("A", "G"): (1, 4, 0)}),
    # Indel records were already read; the placeholder is never stored
    ("AT", "A,{}", "1/2", "PASS", {("A", "C"): (1, 4, 0), ("AT", "A"): (1, 4, 0)}),
    # Only the placeholder is carried, or listed: no variant
    ("A", "C,{}", "0/2", "PASS", {("A", "C"): (1, 4, 0)}),
    ("A", "{}", "0/1", "PASS", {("A", "C"): (1, 4, 0)}),
    # Failed calls count as failed, not as reference
    ("A", "C,{}", "0/1", "LowQual", {("A", "C"): (1, 2, 1)}),
    ("A", "C,{}", "./.", "LowQual", {("A", "C"): (1, 2, 1)}),
])
def test_other_alleles_are_kept(tmp_path, placeholder, ref, alts, gt, filt, expected):
    assert _query(tmp_path, (ref, alts.format(placeholder), gt, filt, ".")) == expected


def test_svtype_records_keep_their_snvs(tmp_path):
    counts = _query(tmp_path, ("A", "C,<DEL>", "0/1", "PASS", "SVTYPE=DEL"))
    assert counts == {("A", "C"): (2, 4, 0)}


# What SVTYPE changes is whether indels are read, never the SNVs of the record
@pytest.mark.parametrize("ref, alts, gt, filt, expected", [
    ("A", "C", "0/1", "PASS", [("C", 1, True)]),
    ("A", "C,*", "0/1", "PASS", [("C", 1, True)]),
    ("A", "*,C", "1/2", "PASS", [("C", 1, True)]),
    ("A", "C,<NON_REF>", "1/1", "PASS", [("C", 2, True)]),
    ("A", "C,<DEL>", "0/1", "PASS", [("C", 1, True)]),
    ("A", "C,*", "0/1", "LowQual", [("C", 1, False)]),
    # The symbolic allele is not stored
    ("A", "C,<DEL>", "0/2", "PASS", []),
    ("A", "<DEL>", "0/1", "PASS", []),
    # Indels are skipped with or without a placeholder
    ("AT", "A", "0/1", "PASS", []),
    ("AT", "A,*", "0/1", "PASS", []),
    ("A", "C,AT", "1/2", "PASS", [("C", 1, True)]),
])
def test_svtype_alleles_read(tmp_path, ref, alts, gt, filt, expected):
    vcf = tmp_path / "s.vcf"
    vcf.write_text(HEADER.format("S")
                   + f"chr1\t1000\t.\t{ref}\t{alts}\t50\t{filt}\tSVTYPE=DEL\tGT\t{gt}\n")
    out, _, _ = ingest_sample(0, str(vcf), str(tmp_path), "female", "GRCh38")
    rows = pq.read_table(out).to_pylist()
    assert [(r["alt"], r["gt_ac"], r["filter_pass"]) for r in rows] == expected
