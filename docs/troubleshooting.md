# Troubleshooting

---

## create-db Runs Out of Memory

**Symptom:** `create-db` fails with `MemoryError`, `Out of memory`, or a DuckDB `Not enough memory to store` error.

**Cause:** Usually, all the workers together need more memory than the machine has: up to `--build-threads` × `--build-memory`, by default all CPUs × 2 GB. The size of the cohort is rarely the cause, because a worker splits the genotypes that do not fit in `--build-memory`.

**Fix:**

- If a worker was killed, lower the number of parallel build workers: `--build-threads 4`
- If the error is a DuckDB `OutOfMemoryException`, increase per-worker memory: `--build-memory 4GB`

```bash
# Instead of default (all CPUs × 2GB)
afquery create-db ... --build-threads 8
```

Run the same command again to resume: the buckets already built are kept.

Up to v0.9.0 the genotypes were not split, so cohorts of 100,000 genomes needed `--build-memory 8GB` and up to 15 GB per worker.

See [Performance Tuning](advanced/performance.md) for sizing guidance.

---

## Query Returns AN=0

**Symptom:** A query returns `AC=0, AN=0, AF=None` for a variant you know exists.

Common causes include restrictive filters, WES positions outside capture regions, or missing chromosomes. For a step-by-step diagnostic checklist, see [Debugging Results → Unexpected AN=0](advanced/debugging-results.md#1-unexpected-an0).

---

## VCF Annotation Is Slow

**Symptom:** `afquery annotate` takes much longer than expected.

**Fixes:**

- Increase thread count: `--threads 16`
- Check disk I/O: annotation reads many small Parquet files; SSDs are significantly faster than spinning disks
- For very large VCFs (1M+ variants), annotation time scales linearly with variant count

See [Performance Tuning](advanced/performance.md) for general thread and memory sizing guidance.

---

## DuckDB Errors During Build

**Symptom:** Errors like `"Not supported: Writing to Arrow IPC"` or `"Unsupported file format"` during `create-db`.

**Cause:** An older DuckDB version is attempting to write Arrow IPC format for temporary files instead of Parquet.

**Fix:** Upgrade to DuckDB ≥ 0.10:

```bash
pip install --upgrade duckdb
```

AFQuery requires DuckDB to use Parquet for all temporary files. Arrow IPC is not supported.

---

## cyvcf2 ImportError in Workers

**Symptom:** `ImportError: cannot import name 'VCF' from 'cyvcf2'` in worker processes during ingest.

**Cause:** cyvcf2 cannot be pickled for `ProcessPoolExecutor` — it must be imported inside the worker function body.

**Fix:** This is an internal invariant of AFQuery. If you see this error with the latest version, please file a bug report. Do not import cyvcf2 at module level in any code that runs in worker processes.

---

## Wrong Bucket IDs (Silent Bug)

**Symptom:** Queries return no results for known variants, but the database was built without errors.

**Cause:** A DuckDB float-division rounding bug was present in older AFQuery versions. When computing bucket IDs, `CAST(pos / 1000000 AS BIGINT)` rounds floats incorrectly (e.g., position 1,500,000 → bucket 2 instead of 1).

**Fix:** Upgrade to the latest AFQuery version. The fix uses `CAST(pos AS BIGINT) // 1000000` — the integer-division operator — for correct bucket IDs. Rebuild the database after upgrading.

---

## "An update of ... is being applied or was interrupted"

**Symptom:** Every command that reads the database fails with this message.

**Cause:** An `update-db` was stopped while it was putting its files in place. Until that ends, the files on disk belong to two different versions of the database.

**Fix:** If no `update-db` is running, complete it with `afquery update-db --db ./db/ --recover`. See [Interrupted Updates](guides/update-database.md#interrupted-updates).

---

## Compact Takes a Long Time

**Symptom:** `afquery update-db --compact` runs for many minutes or hours.

**Cause:** Compaction rewrites every Parquet file in the database. For large databases (many chromosomes × many buckets), this is expected.

**Recommendation:** Run compact during off-hours or overnight. It is safe to interrupt (resume is not supported; re-run to complete).

---

## Sample Not Found in Remove Operation

**Symptom:** `afquery update-db --remove-samples SAMP_001` fails with `"Sample not found"`.

**Cause:** The sample name is case-sensitive and must match exactly what was in the original manifest.

**Fix:** Check the exact sample name:

```bash
afquery info --db ./db/ --samples | grep SAMP
```

---

## afquery check Reports Errors

**Symptom:** `afquery check --db ./db/` exits non-zero and prints error messages.

**Common errors:**

| Error | Fix |
|-------|-----|
| `Missing Parquet for chromosome chr3` | Rebuild with `create-db --force` or investigate incomplete build |
| `Manifest mismatch: expected N samples, found M` | Database may be partially updated; re-run `update-db` |
| `Capture file missing for wes_v1` | BED file was not provided at build time; rebuild with `--bed-dir` |
| `chr1: both variants/chr1/ ... and variants/chr1.parquet exist` | Samples added by a pre-0.4.1 `update-db` are invisible to queries; rebuild the database with `create-db --force` from the full manifest |
| `The Parquet files hold calls of N sample(s) that are not in the database` | An update with 0.8.0 or earlier was interrupted. Run `afquery update-db --db ./db/ --compact` before adding samples |
| `N sample(s) have no calls at all` (warning) | Expected if their VCFs are empty. Otherwise a removal with 0.8.0 or earlier was interrupted: remove those samples again, and add them back if you want to keep them |

---

## WES Technology Treated as WGS

**Symptom:** AN for WES samples is much higher than expected; positions outside the capture panel return results.

**Cause:** No BED file was found for the technology. When `<tech>.bed` is missing from `--bed-dir`, AFQuery treats the technology as WGS (all positions covered) with a warning.

**Fix:** Verify BED files are present:

```bash
ls ./beds/
# Should include: wes_v1.bed, wes_v2.bed, etc.
```

Then verify the database was built correctly:
```bash
afquery check --db ./db/
```

Look for warnings like `"Capture file missing for wes_v1"`. Rebuild with the BED files if necessary.

---

## Can't get attribute 'SamplePaddedCaptureIndex'

**Cause:** The database has samples with [`padding_bp`](guides/manifest-format.md#padding-capture-regions) above 0, and the installed afquery is 0.8.0 or earlier.

**Fix:** Upgrade to 0.9.0 or later. Do not update that database with an older release.

---

## Capture regions "are empty", or `ParserError`, with a BED that has regions

**Cause:** Before 0.9.0, a BED starting with comments (`#`), `browser` or `track` lines, as Agilent files do, was read as empty or stopped the build.

**Fix:** Rebuild the database with 0.9.0 or later, or remove those lines first.

---

## AC higher than AN, or negative AC_REF

**Cause:** Before 0.9.0, a VCF that repeated a variant with different genotypes (`0/1` and `1/1`) added up both.

**Fix:** Rebuild the database with 0.9.0 or later. The call is then recorded as failed (`N_FAIL`), with a warning.

---

## N_FAIL at a position whose calls are all PASS

**Cause:** The VCF gives the sample no single usable genotype there: it exceeds the sample's ploidy, or the variant is repeated with different genotypes (from 0.9.0, also `0/0` and `0/1`, which used to count as a carrier). The build log names the samples and positions.

A database built with 0.9.0 or earlier also shows it where a sample carries a SNV and an indel that start at the same position, with more than two copies in all (or both in a haploid sample). Later versions accept that genotype, because both can usually lie on one chromosome.

**Fix:** Keep the right record in the VCF and rebuild the database. For a SNV and an indel, the VCF needs no change: rebuild with a version later than 0.9.0. `update-db` does not correct the samples already stored. See [What counts as a failed call](advanced/filter-pass-tracking.md#what-counts-as-a-failed-call).

---

## Carriers missing at records with `*`, `<*>` or `<NON_REF>`

**Cause:** Before 0.9.0, a record not split by allele with one of these ALTs next to a SNV (e.g. `A` to `C,*`) was skipped entirely. So was one with `SVTYPE` and any other ALT next to the SNV.

**Fix:** Rebuild the database with 0.9.0 or later, or [normalize](getting-started/preprocessing.md) the VCFs first.

---

## Next Steps

- [FAQ](faq.md) — common questions and answers
- [Debugging Results](advanced/debugging-results.md) — diagnostic checklist for unexpected results
- [Performance Tuning](advanced/performance.md) — memory and thread configuration for build and query phases
