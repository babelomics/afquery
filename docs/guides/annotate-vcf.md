# Annotate a VCF

`afquery annotate` adds allele frequency information to an existing VCF file as INFO fields. It queries each variant in the VCF against the database and writes results inline.

---

## Basic Usage


```bash
afquery annotate \
  --db ./db/ \
  --input variants.vcf.gz \
  --output annotated.vcf.gz
```

---

## Added INFO Fields

| Field | Type | Number | Description |
|-------|------|--------|-------------|
| `AFQUERY_AC` | Integer | A (per ALT) | Allele count in eligible samples |
| `AFQUERY_AN` | Integer | 1 (per site) | Allele number (total alleles examined, excluding samples in `AFQUERY_N_FAIL`) |
| `AFQUERY_AF` | Float | A (per ALT) | Allele frequency (`AC / AN`); `.` when `AFQUERY_AN=0` |
| `AFQUERY_AC_REF` | Integer | 1 (per site) | Reference allele count (the alleles in `AFQUERY_AN` not taken by any ALT allele stored in the database at the position, including alleles absent from the input record). The reference frequency is `AFQUERY_AC_REF / AFQUERY_AN`. It is not `1 − AFQUERY_AF` at a multi-allelic site, nor `AN − ΣAFQUERY_AC` when the record does not list every stored allele. Not written when no sample is eligible, in which case only `AFQUERY_AN=0` is |
| `AFQUERY_N_HET` | Integer | A (per ALT) | Heterozygous sample count (diploid genotypes) |
| `AFQUERY_N_HOM_ALT` | Integer | A (per ALT) | Homozygous alt sample count (diploid genotypes); on chrM, every carrier |
| `AFQUERY_N_HEMI` | Integer | A (per ALT) | Hemizygous carrier count: males carrying the allele on chrX outside the PARs or on chrY. `0` on autosomes, chrX PARs and chrM |
| `AFQUERY_N_HOM_REF` | Integer | A (per ALT) | Count of samples carrying only the reference allele (homozygous, or hemizygous where haploid), excluding carriers of other ALT alleles at the position (including alleles stored in the database but absent from the input record) |
| `AFQUERY_N_FAIL` | Integer | 1 (per site) | Eligible samples with a failed call (FILTER≠PASS, a genotype inconsistent with the sample's ploidy, or a variant repeated with different genotypes) for any ALT allele at the position, each counted once. Excluded from AC and AN. Mutually exclusive with N_HET/N_HOM_ALT/N_HEMI/N_HOM_REF. |
| `AFQUERY_N_NO_COVERAGE` | Integer | A (per ALT) | Eligible samples whose tech lacks coverage evidence at this position. Excluded from `N_HOM_REF`; still counted in AN. Always `0` unless a coverage-evidence filter is active. See [Coverage Evidence](../advanced/coverage-evidence.md). |

With `--ci`, three more Float fields are added, one value per ALT:

- `AFQUERY_AF_CI_LOW` and `AFQUERY_AF_CI_HIGH`: 95 % Clopper-Pearson interval of `AFQUERY_AF`.
- `AFQUERY_FAF95`: filtering allele frequency at 95 % confidence, `0` if `AFQUERY_AC` ≤ 1.

They are `.` when `AFQUERY_AN=0`. See [Confidence Intervals](../getting-started/understanding-output.md#confidence-intervals-ci).

With `--exclude-no-coverage`, technologies that fail a coverage criterion are [left out of every field](../advanced/coverage-evidence.md#excluding-uncovered-technologies), which usually biases AF upwards.

If the input already has `AFQUERY_*` fields, they are removed along with their header lines, so the output only holds values from the last run. To keep two annotations (e.g. two cohorts), rename the fields of the first with `bcftools annotate --rename-annots` before running the second.

!!! note "Multi-allelic sites"
    Number=A fields have one value per ALT allele (comma-separated for multi-allelic sites). Number=1 fields are shared across all ALT alleles at the same position.

    Sites are defined by position whatever the REF of their alleles, so an insertion, a deletion and a SNV starting at the same position share `AFQUERY_AN`, `AFQUERY_AC_REF` and `AFQUERY_N_FAIL`.

---

## Sample Filtering

Annotate with a specific subgroup:

```bash
afquery annotate \
  --db ./db/ \
  --input variants.vcf \
  --output annotated.vcf \
  --phenotype E11.9 \
  --sex female \
  --tech wgs
```

The INFO fields will reflect AF computed only over the filtered sample set. This allows generating population-specific frequency tracks.

---

## Parallelism

Annotation runs in parallel across variants. By default, all available CPU cores are used:

```bash
afquery annotate \
  --db ./db/ \
  --input variants.vcf \
  --output annotated.vcf \
  --threads 8
```

For large VCFs (100K+ variants), set `--threads` to the number of available cores. Each worker is a process that uses one thread, so `--threads 8` never uses more than 8 cores. Without the option there is one worker per core of the machine: on a shared machine or in a cluster job, always set it to the cores you were given. There is at most one worker per chromosome and 1-Mbp bucket with variants in the VCF.

---


## Using Annotated Output

### BCFtools

Filter variants with high AF:

```bash
bcftools filter -i 'AFQUERY_AF > 0.01' annotated.vcf
```

Extract specific fields:

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AFQUERY_AC\t%AFQUERY_AN\t%AFQUERY_AF\n' annotated.vcf
```

### Python (pysam / cyvcf2)

```python
import cyvcf2

vcf = cyvcf2.VCF("annotated.vcf")
for variant in vcf:
    ac = variant.INFO.get("AFQUERY_AC")
    an = variant.INFO.get("AFQUERY_AN")
    af = variant.INFO.get("AFQUERY_AF")
    print(f"{variant.CHROM}:{variant.POS} AC={ac} AN={an} AF={af}")
```

### R (VariantAnnotation)

```r
library(VariantAnnotation)
vcf <- readVcf("annotated.vcf")
info(vcf)$AFQUERY_AF
```

---

## Full Option Reference

See [CLI Reference → annotate](../reference/cli.md#annotate).

---

## Next Steps

- [Clinical Prioritization](../use-cases/clinical-prioritization.md) — filter annotated VCFs to retain only rare local variants
- [Sample Filtering](sample-filtering.md) — annotate using subgroup-specific AF (phenotype, sex, tech)
- [Understanding Output](../getting-started/understanding-output.md) — what AFQUERY_AF/AC/AN/N_FAIL fields mean
