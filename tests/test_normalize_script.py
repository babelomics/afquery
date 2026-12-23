"""Checks on resources/normalize_vcf.sh."""
import shutil
import subprocess
from pathlib import Path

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


@pytest.mark.skipif(
    any(shutil.which(t) is None for t in ("bcftools", "bgzip", "tabix")),
    reason="bcftools and htslib not available",
)
def test_unfiltered_calls_are_kept(tmp_path):
    """FILTER "." means that no filter was applied, not that one failed."""
    (tmp_path / "ref.fa").write_text(">1\n" + "A" * 200 + "\n")
    header = (
        '##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description="Low quality">\n'
        "##contig=<ID=chr1,length=200>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
    )
    records = [(10, "PASS"), (20, "."), (30, "LowQual")]
    (tmp_path / "in.vcf").write_text(header + "".join(
        f"chr1\t{pos}\t.\tA\tC\t50\t{filt}\t.\tGT\t0/1\n" for pos, filt in records))
    subprocess.run(["bgzip", "in.vcf"], cwd=tmp_path, check=True)
    subprocess.run(["tabix", "in.vcf.gz"], cwd=tmp_path, check=True)
    subprocess.run(["bash", str(SCRIPT), "s1", "in.vcf.gz", "ref.fa", "1"],
                   cwd=tmp_path, check=True, capture_output=True)
    [out] = [p for p in tmp_path.rglob("*.vcf.gz") if p.name != "in.vcf.gz"]
    got = subprocess.run(["bcftools", "query", "-f", "%POS [%GT]\n", str(out)],
                         check=True, capture_output=True, text=True).stdout
    assert got.splitlines() == ["10 0/1", "20 0/1", "30 ./."]
