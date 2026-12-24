"""Checks on resources/normalize_vcf.sh."""
import shutil
import subprocess
from pathlib import Path

import pyarrow.parquet as pq
import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "resources" / "normalize_vcf.sh"

pytestmark = pytest.mark.skipif(shutil.which("bash") is None, reason="bash not available")


def test_script_parses():
    subprocess.run(["bash", "-n", str(SCRIPT)], check=True)


@pytest.mark.parametrize("args", [[], ["s1", "in.vcf.gz"], ["s1", "in.vcf.gz", "ref.fa", "8", "extra"]])
def test_wrong_argument_count_prints_usage(args):
    result = subprocess.run(["bash", str(SCRIPT), *args], capture_output=True, text=True)
    assert result.returncode == 1
    assert "<vcf_id> <vcf> <ref_genome> [threads" in result.stdout


def test_genotype_ploidy_is_left_to_afquery():
    """AFQuery takes ploidy from the sample's sex and the position. fixploidy
    would keep only the first allele of a call (0/1 -> 0), turning a male's
    heterozygous call on chrX into hom-ref and dropping heteroplasmic chrM calls."""
    assert "fixploidy" not in SCRIPT.read_text()


needs_bcftools = pytest.mark.skipif(
    any(shutil.which(t) is None for t in ("bcftools", "bgzip", "tabix")),
    reason="bcftools and htslib not available",
)

HEADER = (
    '##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description="Low quality">\n'
    "##contig=<ID=chr1,length=200>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
)


def _normalize(tmp_path, sequence, records):
    """Run the script on (pos, ref, alt, filter, gt) records; returns its output lines."""
    (tmp_path / "ref.fa").write_text(f">1\n{sequence}\n")
    (tmp_path / "in.vcf").write_text(HEADER + "".join(
        f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\t{filt}\t.\tGT\t{gt}\n"
        for pos, ref, alt, filt, gt in records))
    subprocess.run(["bgzip", "in.vcf"], cwd=tmp_path, check=True)
    subprocess.run(["tabix", "in.vcf.gz"], cwd=tmp_path, check=True)
    subprocess.run(["bash", str(SCRIPT), "s1", "in.vcf.gz", "ref.fa", "1"],
                   cwd=tmp_path, check=True, capture_output=True)
    return subprocess.run(
        ["bcftools", "query", "-f", "%POS %REF>%ALT [%GT]\n", str(tmp_path / "s1_norm.vcf.gz")],
        check=True, capture_output=True, text=True).stdout.splitlines()


@needs_bcftools
def test_unfiltered_calls_are_kept(tmp_path):
    """FILTER "." means that no filter was applied, not that one failed."""
    records = [(pos, "A", "C", filt, "0/1") for pos, filt in ((10, "PASS"), (20, "."), (30, "LowQual"))]
    assert _normalize(tmp_path, "A" * 200, records) == ["10 A>C 0/1", "20 A>C 0/1", "30 A>C ./."]


@needs_bcftools
def test_only_hom_ref_calls_are_dropped(tmp_path):
    calls = ["0", "0/0", "0|0", "0/0/0", "./0", "0/1", "1|0", "1/1", "1", "./1"]
    records = [(10 + i, "A", "C", "PASS", gt) for i, gt in enumerate(calls)]
    kept = [line.split()[-1] for line in _normalize(tmp_path, "A" * 200, records)]
    assert kept == calls[4:]


@needs_bcftools
@pytest.mark.parametrize("sep", ["/", "|"])
def test_allele_listed_but_not_carried_does_not_hide_a_carrier(tmp_path, sep):
    """The first record lists AC>A without copies; the second is the same deletion."""
    from afquery.preprocess.ingest import ingest_sample

    sequence = "G" * 9 + "ACC" + "G" * 188
    records = [(10, "AC", "A,TC", "PASS", f"0{sep}2"), (11, "CC", "C", "PASS", f"0{sep}1")]
    assert _normalize(tmp_path, sequence, records) == [f"10 A>T 0{sep}1", f"10 AC>A 0{sep}1"]
    path, _, inconsistent = ingest_sample(
        0, str(tmp_path / "s1_norm.vcf.gz"), str(tmp_path), "female", "GRCh38")
    calls = pq.read_table(path).to_pylist()
    assert [(c["pos"], c["ref"], c["alt"], c["gt_ac"], c["filter_pass"]) for c in calls] == [
        (10, "A", "T", 1, True), (10, "AC", "A", 1, True)]
    assert inconsistent == []


@needs_bcftools
def test_repeated_records_reach_afquery(tmp_path):
    """AFQuery decides: once if they agree, a failed call if they do not."""
    records = [(10, "A", "C", "PASS", "0/1"), (10, "A", "C", "PASS", "1/1")]
    assert _normalize(tmp_path, "A" * 200, records) == ["10 A>C 0/1", "10 A>C 1/1"]
