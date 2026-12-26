# FILTER=PASS Tracking

AFQuery keeps the calls that fail quality filters (`FILTER≠PASS`) instead of discarding them. A failed call tells you the position was looked at but the sample's genotype there is unknown, which is different both from "variant not present" and from "variant present".

---

## What counts as a failed call

A sample has a failed call at a position when its VCF holds, for any ALT allele there:

- a call carrying the ALT allele with `FILTER` other than `PASS` or `.`;
- a missing genotype (`./.`) at a site that failed a filter;
- calls that carry more alleles than the sample has at the position, such as a heterozygous call (`0/1`) or two ALT alleles (`1/2`) on chrX non-PAR or chrY in a male. SNVs and indels are counted apart, because both can usually lie on one chromosome. These are detected when the VCF is ingested, which logs a warning (see [Genotypes inconsistent with ploidy](ploidy-and-sex-chroms.md#genotypes-inconsistent-with-ploidy)); or
- the same variant (same REF and ALT) repeated with different genotypes, such as `0/1` and `1/1`, or `0/0` and `0/1`, since there is no telling which is right. It logs the same warning. Repeated records that agree count once, and records with different ALTs, as in a split multi-allelic site, are not repeats. [`normalize_vcf.sh`](../getting-started/preprocessing.md) keeps only the first record of a repeated variant, so nothing is left to compare in its output.

These samples are stored in the variant's `fail_bitmap` and reported as `N_FAIL`. A homozygous-reference call (`0/0`) is never stored, so at a failed site it would count as hom-ref; [`normalize_vcf.sh`](../getting-started/preprocessing.md) avoids this by masking every genotype at a failed site as missing.

---

## How failed calls are counted

A failed call is judged per **position**, not per allele: a sample with a failed call for any ALT allele at a position has no reliable genotype there. For every allele at that position, the sample:

- adds nothing to **AC**, even if another record at the position called it with `FILTER=PASS`;
- is left out of **AN**, which counts only the alleles of samples with a usable call;
- is counted in **N_FAIL**, which therefore has the same value on every line of a multi-allelic site;
- stays in **n_eligible**, so `N_HET + N_HOM_ALT + N_HEMI + N_HOM_REF + N_FAIL + N_NO_COVERAGE` still accounts for every eligible sample (see [Multi-allelic sites](../getting-started/understanding-output.md#multi-allelic-sites) for the one exception).

Leaving failed calls out of AN keeps AF an estimate over the genotypes that were actually observed. At every position, AN equals the reference alleles plus the AC of all its ALT alleles, except where a sample carries [more ALT copies than chromosomes](../getting-started/understanding-output.md#multi-allelic-sites).

```bash
afquery query --db ./db/ --locus chr1:925952
```

```
chr1:925952 G>A  AC=142  AN=2728  AF=0.0521  AC_REF=2586  n_eligible=1371  N_HET=138  N_HOM_ALT=2  N_HEMI=0  N_HOM_REF=1224  N_FAIL=7  N_NO_COVERAGE=0
```

The 7 samples with a failed call are part of `n_eligible` (138 + 2 + 1224 + 7 = 1371) but not of AN: 2 × (1371 − 7) = 2728.

### When every eligible sample failed

If all eligible samples have a failed call at a position, AN is 0 and AF is undefined: `NA` in text and TSV output, `null` in JSON and the Python API, an empty cell in `dump`, and `.` in `AFQUERY_AF`. `N_FAIL` still reports how many samples failed.

---

## Counting failed calls as reference

`--fail-as-ref` (`fail_as_ref=True` in the Python API) keeps samples with a failed call in AN, counting them as homozygous reference. It is available on `query`, `annotate` and `dump`, and changes only AN, AF and `AC_REF`. The failed samples still add nothing to AC and are still reported in `N_FAIL`.

```bash
afquery query --db ./db/ --locus chr1:925952 --fail-as-ref
```

```
chr1:925952 G>A  AC=142  AN=2742  AF=0.0518  AC_REF=2600  n_eligible=1371  N_HET=138  N_HOM_ALT=2  N_HEMI=0  N_HOM_REF=1224  N_FAIL=7  N_NO_COVERAGE=0
```

Because every failed sample is then treated as a non-carrier, the AF is never higher than the default one, which makes it a conservative lower estimate when a site has many failures. Their alleles are counted as reference in `AC_REF`, so the relation between `AN`, `AC_REF` and AC does not change, but `AC_REF` then includes alleles that were never called reference. A sample whose call failed for one allele of a multi-allelic position is failed for all of them, so a confirmed ALT call of that sample at the same position is also counted as reference.

---

## Finding the failed samples

`afquery variant-info` lists each sample with a failed call at the position as genotype `alt` with filter `FAIL`, along with its technology and phenotypes. This shows whether failures cluster in one technology or sample group. See [Variant Info](../guides/variant-info.md).

```bash
afquery variant-info --db ./db/ --locus chr1:925952
```

---

## VCF annotation

`afquery annotate` writes the same per-position values: `AFQUERY_AN` excludes failed calls and `AFQUERY_N_FAIL` counts each failed sample once per site. See [Understanding Output](../getting-started/understanding-output.md#vcf-annotation-fields) for the full set of `AFQUERY_*` fields.

---

## Next Steps

- [Understanding Output](../getting-started/understanding-output.md) — interpreting N_FAIL in query and annotate results
- [ACMG Criteria](../use-cases/acmg-use-cases.md) — using N_FAIL to assess site quality before applying BA1/PM2
- [Debugging Results](debugging-results.md) — diagnosing unexpectedly high N_FAIL values
