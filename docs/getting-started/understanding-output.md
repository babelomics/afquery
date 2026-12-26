# Understanding Output

This page explains what each field in AFQuery output means and how to interpret special cases.

---

## Output Fields

| Field | Type | Description |
|-------|------|-------------|
| **AC** | int | Allele count — number of alt allele copies in eligible samples |
| **AN** | int | Allele number — alleles of the eligible samples with a usable call at this position, adjusted for ploidy. Samples in `N_FAIL` are left out (counted as hom-ref with `--fail-as-ref`) |
| **AF** | float | Allele frequency — `AC / AN`. `NA` (text/TSV) or `null` (JSON) when AN=0 |
| **AC_REF** | int | Reference allele count — the alleles in AN not taken by any ALT allele stored at this position (whatever its REF). It is the same on every line of a position and equals `AN − AC` at a biallelic site. The reference frequency is `AC_REF / AN` (see [Multi-allelic sites](#multi-allelic-sites)) |
| **N_HET** | int | Number of eligible samples heterozygous for the alt allele: a diploid `0/1` genotype |
| **N_HOM_ALT** | int | Number of eligible samples homozygous for the alt allele: a diploid `1/1` genotype. On chrM every carrier is counted here, whatever its GT, because AFQuery records no heteroplasmy. See [Ploidy](../advanced/ploidy-and-sex-chroms.md#genotype-counting). |
| **N_HEMI** | int | Number of eligible hemizygous carriers: males carrying the alt allele on chrX outside the PARs or on chrY, where they have a single copy (GT `1`, or `1/1` written diploid). Always `0` on autosomes, chrX PARs, chrM and for females. |
| **N_HOM_REF** | int | Number of eligible samples carrying only the reference allele (GT=0/0, or GT=0 where haploid — for a male on chrX non-PAR or chrY that is hemizygous for the reference, and on chrM a non-carrier). Samples carrying another ALT allele at the same position are not counted (see [Multi-allelic sites](#multi-allelic-sites)). |
| **n_eligible** | int | Number of eligible samples — those passing the sex/phenotype/tech filters, covered at this position, and carrying at least one copy of the locus (females are not eligible on chrY, and nobody is in the chrY PARs) |
| **N_FAIL** | int | Number of eligible samples with a failed call for any allele at this position — a call with FILTER≠PASS, a genotype inconsistent with the sample's ploidy such as `0/1` in a male on chrX non-PAR, or a variant repeated with different genotypes — the same value for every allele there. These samples are counted *only* in N_FAIL, not in N_HET, N_HOM_ALT, N_HEMI or N_HOM_REF, and are left out of AC and AN. See [FILTER=PASS Tracking](../advanced/filter-pass-tracking.md). |
| **N_NO_COVERAGE** | int | Number of eligible samples whose tech lacks coverage evidence at this position. Excluded from `N_HOM_REF`; they still count in AN. Always `0` unless a coverage-evidence filter is active, and `0` with [`--exclude-no-coverage`](../advanced/coverage-evidence.md#excluding-uncovered-technologies), which removes those technologies instead. See [Coverage Evidence](../advanced/coverage-evidence.md). |


---

## Confidence Intervals (--ci)

`query` and `annotate` accept `--ci`. `dump` does not. It adds three values computed from the reported AC and AN:

| Field | Description |
|-------|-------------|
| **AF_CI_LOW** | Lower bound of the 95 % Clopper-Pearson (exact binomial) interval of AF |
| **AF_CI_HIGH** | Upper bound of the same interval |
| **FAF95** | Filtering allele frequency at 95 % confidence. `0` when AC ≤ 1 |

In `annotate` they are the `AFQUERY_AF_CI_LOW`, `AFQUERY_AF_CI_HIGH` and `AFQUERY_FAF95` INFO fields. All three are missing when AN = 0.

### Why it matters

AC=0 does not prove that a variant is ultra-rare. In a cohort of 1,000 WGS samples (AN=2000), annotate a variant nobody carries:

```bash
afquery annotate --db ./db/ --input in.vcf --output out.vcf --ci
```

```
AFQUERY_AC=0;AFQUERY_AN=2000;AFQUERY_AF=0;...;AFQUERY_AF_CI_LOW=0;AFQUERY_AF_CI_HIGH=0.001842739793;AFQUERY_FAF95=0
```

The data are still compatible with an AF of about 0.18 % (1 in 540 alleles). A threshold such as AF < 0.0001 cannot be established with this cohort.

!!! note "`query` lists stored variants only"
    A variant that no sample carries is not in the database, so `query` returns no row for it. Use `annotate` to get AC=0 with its AN and interval.

### Limits

- The values assume independent alleles. Relatives, population structure and inbreeding make the interval too narrow.
- FAF95 treats the queried samples as one group. It is **not** equivalent to the gnomAD grpmax FAF, which is computed per population. To get values per population, filter by a population tag with `--phenotype` and compare the groups.

---

## Output Formats

### Text (default)

```bash
afquery query --db ./db/ --locus chr1:925952 --ref G --alt A
```

```
chr1:925952 G>A  AC=3  AN=120  AF=0.0250  AC_REF=117  n_eligible=60  N_HET=1  N_HOM_ALT=1  N_HEMI=0  N_HOM_REF=58  N_FAIL=0  N_NO_COVERAGE=0
```

### TSV

```bash
afquery query --db ./db/ --locus chr1:925952 --ref G --alt A --format tsv
```

```
chrom	pos	ref	alt	AC	AN	AF	AC_REF	n_eligible	N_HET	N_HOM_ALT	N_HEMI	N_HOM_REF	N_FAIL	N_NO_COVERAGE
chr1	925952	G	A	3	120	0.025000	117	60	1	1	0	58	0	0
```

### JSON

```bash
afquery query --db ./db/ --locus chr1:925952 --ref G --alt A --format json
```

```json
{
  "chrom": "chr1",
  "pos": 925952,
  "ref": "G",
  "alt": "A",
  "AC": 3,
  "AN": 120,
  "AF": 0.025,
  "AC_REF": 117,
  "n_eligible": 60,
  "N_HET": 1,
  "N_HOM_ALT": 1,
  "N_HEMI": 0,
  "N_HOM_REF": 58,
  "N_FAIL": 0,
  "N_NO_COVERAGE": 0
}
```

---

## Special Cases

### AN=0 and AF=None

AN=0 means no eligible sample has a usable call at this position. This happens when:

- All eligible samples are WES or panels and the position is outside capture regions
- The phenotype/sex/technology filter excludes all samples
- The chromosome is not in the database
- Every eligible sample has a failed call there (`N_FAIL` = `n_eligible`)

In the first three cases `query` returns no line for the position; in the last one it reports the variant with AN=0.


!!! warning "AN=0 does not mean the variant is absent"
    AN=0 means AFQuery has no data to compute frequency. It is not evidence of rarity.

### Multi-allelic sites

Each ALT allele at a position is reported on its own line, and its counts refer to
that allele only. A sample carrying a different ALT allele at the same position
(for example `G/T` on the `G>A` line) is neither a carrier nor homozygous
reference for this allele, so it appears in none of `N_HET`, `N_HOM_ALT`,
`N_HEMI`, `N_HOM_REF`, `N_FAIL` or `N_NO_COVERAGE`. The six counts add up to
`n_eligible` at biallelic sites; at a multi-allelic site they fall short by the
number of such samples. AC, AN and AF are not affected.

AN, `AC_REF` and `N_FAIL` describe the position, so they are the same on every
line of a multi-allelic site, and AN equals `AC_REF` plus the AC of all its ALT
alleles, with one exception below. A sample with a failed call for any of the
alleles is counted in `N_FAIL` on every line. Sites are defined by position whatever the REF of their
alleles, so after normalization an insertion, a deletion and a SNV starting at
the same position share AN, `AC_REF` and `N_FAIL`.

A SNV and an indel at one position can lie on the same chromosome, which then
adds one to the AC of each but one to AN. AFQuery does not store the phase, so it
takes each ALT copy to be on a different chromosome while the sample has enough
of them. A sample with more ALT copies than chromosomes, such as `1/1` for the SNV
and `0/1` for the indel, has no reference allele. Where there are such samples, `AC_REF`
plus the AC of all the ALT alleles is more than AN.

The reference frequency is therefore `AC_REF / AN`, not `1 − AF`. With AN=16,
a deletion with AC=4 and an insertion with AC=2 at one position, `AC_REF` is 10
and the reference frequency 0.625, while `1 − AF` gives 0.75 and 0.875.
`N_HOM_REF` cannot replace `AC_REF` either, because it counts samples rather
than alleles and leaves out the reference copy of heterozygous carriers.

A sample with two different ALT alleles (`GT=1/2`) is counted as heterozygous on
both lines.

### Warnings

afquery emits a `AfqueryWarning` to stderr when a query may silently return fewer or no results. Common causes:

| Situation | Warning message |
|-----------|----------------|
| Chromosome not in database | `Chromosome 'chrXX' has no data in this database. Available: [...]` |
| Unknown phenotype code (include) | `Phenotype 'CODE' not in database — include will match 0 samples.` |
| Unknown phenotype code (exclude) | `Phenotype 'CODE' not in database — exclude has no effect.` |
| Unknown technology name (include) | `Technology 'NAME' not in database — include will match 0 samples.` |
| Unknown technology name (exclude) | `Technology 'NAME' not in database — exclude has no effect.` |
| Contradictory filters (e.g. include + exclude same code) | `Sample filter produces an empty eligible set — all queries will return AN=0.` |

Use `--no-warn` to suppress these warnings:

```bash
afquery query --db ./my_db/ --locus chr22:1000 --no-warn
afquery annotate --db ./my_db/ --input in.vcf --output out.vcf --no-warn
```

### AC=0 with High AN

AC=0 with a high AN (e.g., AN=4000) means the variant was **not observed** in a well-covered cohort. This is evidence that the variant is rare in your population. How rare depends on AN: see [`--ci`](#confidence-intervals-ci).


### N_FAIL > 0

When N_FAIL > 0, some eligible samples had a non-PASS filter at this position in their source VCF, and AF is computed over the remaining samples. A high N_FAIL relative to `n_eligible` may indicate a problematic site (e.g., systematic sequencing artifacts). Consider filtering positions where more than 10% of eligible samples failed (`N_FAIL / n_eligible > 0.1`).

---

## VCF Annotation Fields

When using `afquery annotate`, the following INFO fields are added to each variant:

| INFO field | Number | Description |
|-----------|--------|-------------|
| `AFQUERY_AC` | A (per ALT) | Allele count — one value per ALT allele |
| `AFQUERY_AN` | 1 (per site) | Allele number — shared across all ALT alleles; excludes samples in `AFQUERY_N_FAIL` |
| `AFQUERY_AF` | A (per ALT) | Allele frequency — one value per ALT allele; `.` when `AFQUERY_AN=0` |
| `AFQUERY_AC_REF` | 1 (per site) | Reference allele count — the alleles in `AFQUERY_AN` not taken by any ALT allele stored at the position, including alleles the record does not list |
| `AFQUERY_N_HET` | A (per ALT) | Heterozygous sample count per ALT allele (diploid) |
| `AFQUERY_N_HOM_ALT` | A (per ALT) | Homozygous alt sample count per ALT allele (diploid; every carrier on chrM) |
| `AFQUERY_N_HEMI` | A (per ALT) | Hemizygous carrier count per ALT allele: males on chrX outside the PARs and on chrY |
| `AFQUERY_N_HOM_REF` | A (per ALT) | Count of samples carrying only the reference allele per ALT allele (homozygous, or hemizygous where haploid), excluding carriers of other ALT alleles at the position |
| `AFQUERY_N_FAIL` | 1 (per site) | Samples with a failed call for any ALT allele at the position, each counted once |
| `AFQUERY_N_NO_COVERAGE` | A (per ALT) | Eligible samples whose tech lacks coverage evidence at this position. Always `0` unless a coverage-evidence filter is active. See [Coverage Evidence](../advanced/coverage-evidence.md). |

With `--ci`, the [confidence bounds](#confidence-intervals-ci) `AFQUERY_AF_CI_LOW`, `AFQUERY_AF_CI_HIGH` and `AFQUERY_FAF95` are added too (Float, per ALT).

!!! note "Multi-allelic sites"
    Number=A fields have one value per ALT allele (comma-separated for multi-allelic sites). Number=1 fields are shared across all ALT alleles at the same position.

These fields can be used directly in downstream filtering with `bcftools filter`:

```bash
# Keep variants rare in cohort with sufficient coverage
bcftools filter -i 'AFQUERY_AF < 0.001 && AFQUERY_AN >= 1000' annotated.vcf.gz
```

---

## Next Steps

- [Key Concepts](concepts.md) — how AC, AN, and AF are computed
- [Sample Filtering Guide](../guides/sample-filtering.md) — phenotype, sex, and technology filters
- [Annotate a VCF](../guides/annotate-vcf.md) — add AFQUERY_AF/AC/AN fields to a patient VCF
- [Clinical ACMG Use Cases](../use-cases/acmg-use-cases.md) — applying local AF to ACMG BS1/PM2 criteria
