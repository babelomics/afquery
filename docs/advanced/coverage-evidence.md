# Coverage Evidence

Standard variant-only VCFs do not record hom-ref calls. When a sample has no
entry at a position, AFQuery has to decide whether the sample is genuinely
homozygous reference or simply was not sequenced there. For **fully-covered
techs** — those registered without a BED capture file in the manifest, so
every position is assumed to be sequenced — the answer is unambiguous. For
**partially-covered techs** (whole-exome kits, gene panels), the BED proves a
position was *targeted* by the assay, not that *this* sample was sequenced
deeply enough to call a confident hom-ref.

`N_NO_COVERAGE` lets you label that uncertain subset instead of forcing it
into `N_HOM_REF`. The flags below decide *which* samples land there.

---

## What `N_NO_COVERAGE` represents

`N_NO_COVERAGE` counts eligible samples whose hom-ref status is not trusted
under the active criteria. At a biallelic site the genotype invariant becomes:

```
N_HET + N_HOM_ALT + N_HEMI + N_HOM_REF + N_FAIL + N_NO_COVERAGE = n_eligible
```

At a multi-allelic site, eligible samples that carry only another ALT allele at
the position fall in none of these categories for this allele, so the sum is
lower than `n_eligible` by exactly that number of samples.

By default, samples in `N_NO_COVERAGE` remain in `eligible` and contribute to
`AN`, so AC/AN/AF do not change. The exception is
[`--exclude-no-coverage`](#excluding-uncovered-technologies), which removes
them from AN and can raise AF. Without that flag, two rules always hold:

- **Carriers are never reclassified.** A sample with a `het`, `hom`, or
  `fail` call at the position stays in its category. `N_NO_COVERAGE` only
  draws from non-carriers.
- **Fully-covered samples are never gated.** Every coverage flag is a
  *per-tech* decision evaluated only on partially-covered techs. Samples on
  fully-covered techs are always treated as hom-ref when they have no
  carrier call.

---

## Cohort-evidence gates at query time

These flags use only the carriers already present in your cohort to decide
whether each partially-covered tech has enough evidence to trust hom-ref at a
position. They run at query time, so no database rebuild is needed.

| Flag | Effect |
|------|--------|
| `--min-pass K`     | A partially-covered tech must have ≥K PASS carriers (`het ∪ hom`) at the position. Carriers of any ALT allele there count, since each shows the position was sequenced. If it falls short, all of its non-carrier samples move from `N_HOM_REF` to `N_NO_COVERAGE`. |
| `--min-observed K` | Same shape, but counts every recorded carrier (`het ∪ hom ∪ fail`). Useful when a non-PASS call still proves the position was sequenced. |

When both flags are >0, both must hold (AND). The default `0` disables the
gate.

`afquery annotate` applies the same gates to input alleles that are not in the
database. At a position where no sample has any call, no tech has evidence, so
under any active gate the non-carriers of partially-covered techs are reported
as `N_NO_COVERAGE`.

!!! tip
    If your VCFs do not carry `FORMAT/DP` or `FORMAT/GQ`, these are the
    flags you want. They are the cheapest option and apply to any database.

### Worked example

The numbers below are illustrative; concrete values depend on your cohort.

Default query — every BED-covered non-carrier counts as hom-ref:

```bash
afquery query --db ./db/ --locus chr1:925952
```

```
chr1:925952 G>A  AC=142  AN=2742  AF=0.0518  AC_REF=2600  n_eligible=1371  N_HET=138  N_HOM_ALT=2  N_HEMI=0  N_HOM_REF=1231  N_FAIL=0  N_NO_COVERAGE=0
```

Now require at least one PASS carrier per partially-covered tech:

```bash
afquery query --db ./db/ --locus chr1:925952 --min-pass 1
```

```
chr1:925952 G>A  AC=142  AN=2742  AF=0.0518  AC_REF=2600  n_eligible=1371  N_HET=138  N_HOM_ALT=2  N_HEMI=0  N_HOM_REF=1108  N_FAIL=0  N_NO_COVERAGE=123
```

Samples on partially-covered techs that did not contribute a single PASS
carrier at this position have moved out of `N_HOM_REF` and into
`N_NO_COVERAGE`. `AC`, `AN`, and `AF` are unchanged: the samples are still
eligible, they just no longer count as confident hom-refs.

---

## Quality-aware filtering at database creation

If your VCFs carry `FORMAT/DP`, `FORMAT/GQ`, or you trust the `QUAL` column,
you can demand that carriers meet quality thresholds before they count as
evidence for hom-ref. These flags apply when you create the database, so the
coverage decision is baked in.

| Flag (`create-db`) | Effect |
|--------------------|--------|
| `--min-dp D`     | Minimum `FORMAT/DP` per carrier. |
| `--min-gq G`     | Minimum `FORMAT/GQ` per carrier. |
| `--min-qual Q`   | Minimum VCF `QUAL` per carrier. |
| `--min-covered K`| Per partially-covered tech, the position is "trusted" only if at least K of its carriers pass the quality thresholds. Non-carriers of failing positions are recorded as `N_NO_COVERAGE`. Carriers of any ALT allele at the position count, so every allele of a multi-allelic site gets the same verdict; samples carrying another allele there are never counted as `N_NO_COVERAGE`. |

A carrier counts as quality-passing only if **all** active thresholds hold
(unset thresholds are simply ignored). At least one of these flags must be
non-zero to enable quality-aware coverage filtering — without that, queries
fall back to the cohort-evidence gates above.

```bash
afquery create-db \
  --manifest samples.tsv \
  --output-dir ./db/ \
  --genome-build GRCh38 \
  --bed-dir ./beds/ \
  --min-dp 30 --min-gq 20 --min-covered 1
```

!!! note
    The chosen thresholds are recorded with the database and re-applied
    automatically when you grow it via `update-db --add-samples`. You do
    not re-pass them on each update.

Enabling quality-aware filtering requires creating (or re-creating) the
database; existing databases without quality data must be rebuilt.

### Tightening at query time — `--min-quality-evidence`

Once a database has been built with at least one of `--min-dp`,
`--min-gq`, `--min-qual`, or `--min-covered`, you can tighten the gate at
query time without rebuilding:

```bash
afquery query --db ./db/ --locus chr1:925952 --min-quality-evidence 5
```

`--min-quality-evidence K` requires each partially-covered tech to have ≥K
quality-passing carriers of any ALT allele at the position. Non-carriers of failing techs
(other than those already filtered at build time) move to `N_NO_COVERAGE`.

Running the flag against a database that was not built with quality data
exits with a clear error:

```
This database was not built with coverage quality data.
Re-create with --min-dp / --min-gq to use --min-quality-evidence.
```

---

## Excluding uncovered technologies

`--exclude-no-coverage` (`query`, `annotate` and `dump`) changes what happens to a technology that fails a coverage criterion at a position. The criteria are `--min-pass`, `--min-observed`, `--min-quality-evidence` and the database's own `--min-covered`.

By default only its non-carriers move to `N_NO_COVERAGE`, and they stay in AN. With the flag, **the whole technology is dropped at that position, carriers and failed calls included**, as if its BED did not cover it. AC, AN and `n_eligible` go down, and `N_NO_COVERAGE` is `0`. Technologies without a BED are never dropped.

!!! warning "AF is usually biased upwards"
    Whether a technology is kept depends on its own carriers. The dropped ones are mostly those with few or no carriers, so the remaining AF is usually too high, above all for rare variants and small technologies. The flag helps when a technology in fact covers nothing at the position and many carriers would be expected in it. Do not treat it as a conservative estimate. AFQuery emits an `AfqueryWarning` each time the flag is used.

The example uses the eight samples of [Padding Capture Regions](../guides/manifest-format.md#padding-capture-regions). No `wes_v2` sample carries the variant:

```bash
afquery query --db ./db/ --locus chr1:1500 --min-pass 1
afquery query --db ./db/ --locus chr1:1500 --min-pass 1 --exclude-no-coverage
```

```
chr1:1500 A>G  AC=4  AN=16  AF=0.2500  AC_REF=12  n_eligible=8  N_HET=2  N_HOM_ALT=1  N_HEMI=0  N_HOM_REF=3  N_FAIL=0  N_NO_COVERAGE=2
chr1:1500 A>G  AC=4  AN=12  AF=0.3333  AC_REF=8  n_eligible=6  N_HET=2  N_HOM_ALT=1  N_HEMI=0  N_HOM_REF=3  N_FAIL=0  N_NO_COVERAGE=0
```

If no eligible sample is left, `query` and `dump` omit the variant, and `annotate` writes `AFQUERY_AN=0`. A database built with `--min-covered` needs no other flag. With no active criterion the flag does nothing, and a warning says so.

### Groups in `dump`

In a disaggregated dump the query-time criteria are evaluated **within each group**, on its own carriers. A technology kept in the whole population can be dropped from a group, so the groups need not add up to the total.

```bash
afquery dump --db ./db/ --by-sex --min-pass 1 --exclude-no-coverage \
  --chrom chr1 --start 1500 --end 1500
```

Selected columns of the output:

| Columns | AC | AN | n_eligible |
|---------|----|----|------------|
| total | 4 | 12 | 6 |
| `_female` | 4 | 6 | 3 |
| `_male` | 0 | 2 | 1 |

No male `wes_v1` sample carries the variant, so that technology is dropped from the male group. It is kept in the total thanks to the female carriers. Only the build-time `--min-covered` gives the same verdict in all groups.

---

## Which samples are counted

The criteria do not count the same samples of a technology:

| Criterion | Counts carriers among |
|-----------|-----------------------|
| `--min-pass`, `--min-observed`, `--min-quality-evidence` | the samples that are **eligible at the position**: selected by the filters and covered there |
| `--min-covered` | **every sample** of the technology in the database |

Without padding, every sample of a kit is covered at the same positions. Then the only difference is the filters: `--min-pass 2` can fail for `--sex male` and hold for the whole cohort, while `--min-covered` gives one verdict for all queries.

Different [`padding_bp`](../guides/manifest-format.md#padding-capture-regions) values in one kit add a difference in the flanks, where only the samples with enough margin are eligible. Suppose a kit has 100 samples, 10 of them with `padding_bp=100`, and a position 50 bp outside its regions:

- Only the 10 padded samples count in AN. The other 90 are not covered there, whatever the criteria.
- `--min-pass 2` needs 2 PASS carriers **among those 10**. A threshold that is easy to meet inside the regions is much stricter in the flanks, so more samples move to `N_NO_COVERAGE`.
- `--min-covered 2` also counts quality-passing carriers among the 90 unpadded samples. Callers often report variants outside the capture regions, so those calls can validate the position for the 10 padded samples, although the carriers themselves count in neither AC nor AN.

In both cases one batch is evidence for another: the criteria are evaluated per technology, not per `padding_bp` value. If a batch should be judged on its own calls, register it under its own `tech_name`.

---

## Choosing thresholds

Three concrete profiles, ordered from cheapest to strictest:

- **Pure-genotype cohorts** (no `FORMAT/DP` / `FORMAT/GQ` / reliable `QUAL`)
  Use `--min-pass 1` at query time. Or `--min-observed 1` if you want
  failed calls to also count as evidence the position was sequenced.
  No rebuild needed; conservative — positions where your cohort happens to
  have zero PASS calls flip to `N_NO_COVERAGE`.

- **Cohorts with `FORMAT/DP` and `FORMAT/GQ`**
  Build with `--min-dp 20 --min-gq 20 --min-covered 1`. Carriers with low
  confidence stop validating positions, and the decision is stored in the
  database — every query benefits without further flags.

- **High-stakes clinical interpretation**
  Layer `--min-quality-evidence 3` (or higher) on top of a quality-aware
  database to demand multiple independent quality-passing carriers per tech
  before trusting hom-ref.

---

## How the filters combine

`N_NO_COVERAGE` is the union of:

1. samples whose tech failed the build-time `--min-covered` gate;
2. samples whose tech failed `--min-pass` / `--min-observed` at query time;
3. samples whose tech failed `--min-quality-evidence`.

Carriers are never included; the same sample is never counted twice.
With `--exclude-no-coverage`, the technologies failing any of these criteria are
[dropped entirely](#excluding-uncovered-technologies) instead.

---

## Next Steps

- [Understanding Output](../getting-started/understanding-output.md) —
  field definitions for `N_HOM_REF`, `N_FAIL`, and `N_NO_COVERAGE`
- [FILTER=PASS Tracking](filter-pass-tracking.md) —
  the related `N_FAIL` field for failed-quality carrier calls
- [Technology Integration](../use-cases/technology-integration.md) —
  mixing whole-genome, whole-exome, and panel data in one cohort
- [Debugging Results](debugging-results.md) —
  diagnosing unexpected `N_NO_COVERAGE` or AN values
