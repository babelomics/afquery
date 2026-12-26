# Update a Database

`afquery update-db` adds new samples, removes existing samples, updates sample metadata, and compacts the database to reclaim space.

### Update Timeline

```mermaid
graph TD
    A["Initial Build<br/>1000 samples<br/>DB v1.0"]
    B["Add Batch 2<br/>+500 samples<br/>DB v1.1"]
    C["Add Batch 3<br/>+300 samples<br/>DB v1.2"]
    D["Remove<br/>50 samples<br/>DB v1.3"]
    E["Compact<br/>reclaim 2% disk<br/>DB v1.3c"]

    A -->|--add-samples batch2.tsv| B
    B -->|--add-samples batch3.tsv| C
    C -->|--remove-samples SAMP_*| D
    D -->|--compact| E

    style A fill:#e3f2fd
    style B fill:#fff3e0
    style C fill:#fff3e0
    style D fill:#ffebee
    style E fill:#e8f5e9
```

---

## Add Samples

Provide a new manifest TSV with the samples to add:

```bash
afquery update-db \
  --db ./db/ \
  --add-samples new_samples.tsv
```

The new manifest follows the same format as the original (see [Manifest Format](manifest-format.md)). New samples are assigned monotonically increasing sample IDs.

New variants are merged into the per-chromosome bucket files the database already uses; buckets are created on demand, and no new top-level Parquet file is produced. See [Data Model](../reference/data-model.md#storage-layouts).

To add multiple manifests at once:

```bash
afquery update-db \
  --db ./db/ \
  --add-samples batch1.tsv \
  --add-samples batch2.tsv
```

For WES samples, provide the BED file directory:

```bash
afquery update-db \
  --db ./db/ \
  --add-samples new_samples.tsv \
  --bed-dir ./beds/
```

### Samples stored by an earlier version

`update-db` does not read again the VCFs of the samples already in the database, so they keep the genotypes that the version that ingested them recorded. In particular, 0.9.0 and earlier recorded as failed the samples with a SNV and an indel at the same position and more copies in all than their ploidy. To correct them, [create the database again](create-database.md) (see [Genotypes inconsistent with ploidy](../advanced/ploidy-and-sex-chroms.md#genotypes-inconsistent-with-ploidy)).

### Padding of new samples

The new manifest may have a [`padding_bp`](manifest-format.md#padding-capture-regions) column:

- New samples can use any margin, whether or not the stored samples are padded.
- Stored samples keep their margin. It cannot be changed: `--update-sample` only edits `sex` and `phenotype_codes`.
- A technology already in the database keeps its stored capture regions. If the BED in `--bed-dir` has other regions, `update-db` ignores it and warns:

```
AfqueryWarning: beds2/wes_v1.bed differs from the capture regions stored for technology 'wes_v1'. The BED is ignored and the stored regions also apply to the new samples. If they were captured with other regions, add them under a new tech_name.
```

!!! warning "Do not update a padded database with an older release"
    afquery 0.8.0 and earlier cannot query a database with padded samples. They fail with `Can't get attribute 'SamplePaddedCaptureIndex'`. Some of their `update-db` operations still succeed and do not know about the margins. Use 0.9.0 or later for every operation.

### Coverage-evidence handling

If the database was created with `--min-dp` / `--min-gq` / `--min-qual` /
`--min-covered`, the existing thresholds are read from the database and
re-applied to all samples — old and new. There is no `update-db` flag to
override them; thresholds are fixed at creation time so that quality
decisions are comparable across batches.

When new carriers push a partially-covered tech above the `--min-covered`
threshold at positions that were previously below it, those positions are
re-evaluated and their non-carrier samples once again count as `N_HOM_REF`
instead of `N_NO_COVERAGE`. Because that value derives from the tech bitmaps of
the whole cohort rather than from which file received rows, the recomputation
spans **every bucket of every chromosome the database holds**, not only the ones
the new samples carry variants on. Skipping the rest would leave an added WES
sample counted as `N_HOM_REF` everywhere else its capture BED reaches. Only a
batch that puts a sample into a capture-based technology can move those bitmaps,
so a WGS-only batch still visits nothing beyond its own chromosomes; adding a
WES sample to a large database rewrites broadly and takes minutes rather than
seconds.

VCFs added via `update-db` should preserve `FORMAT/DP` and `FORMAT/GQ` (the
bundled `resources/normalize_vcf.sh` does so by default). Samples without
those fields are still merged correctly but contribute no quality evidence.

See [Coverage Evidence](../advanced/coverage-evidence.md) for the full flag
reference and when to use each one.

---

## Remove Samples

Remove one or more samples by name:

```bash
afquery update-db \
  --db ./db/ \
  --remove-samples SAMP_001
```

Remove multiple samples:

```bash
afquery update-db \
  --db ./db/ \
  --remove-samples SAMP_001,SAMP_002,SAMP_003
```

Or repeat the flag:

```bash
afquery update-db \
  --db ./db/ \
  --remove-samples SAMP_001 \
  --remove-samples SAMP_002
```

!!! note
    Removal marks the sample as inactive and clears its bit from all bitmaps. The physical bit position is not reused. Run `--compact` after removing many samples to reclaim disk space.

---

## Compact

After removing samples, compact the database to remove dead bits and reduce disk usage:

```bash
afquery update-db \
  --db ./db/ \
  --compact
```

This rewrites all Parquet files, removing bits for deleted samples. For large databases, compact runs in parallel and may take several minutes.

### When to Compact

- After removing more than 5–10% of samples
- When disk space is a concern
- Before archiving or sharing the database

---

## Combine Operations

Operations can be combined in a single command:

```bash
afquery update-db \
  --db ./db/ \
  --remove-samples SAMP_OLD_001 \
  --add-samples new_cohort.tsv \
  --compact
```

Operations execute in this order: remove → add → compact.

---

## Interrupted Updates

Each operation is applied completely or not at all, even if the process is killed or the disk fills up. `--add-samples` and `--remove-samples` write the new files to `.update_staging` inside the database, and put them in place at the end.

| Interrupted | Database | What to do |
|-------------|----------|------------|
| While preparing the files | Unchanged. Queries keep working. | Run the same command again. |
| While putting the files in place | Queries, `info` and `check` fail with a message that asks for `--recover`. | Complete the update: `afquery update-db --db ./db/ --recover` |
| During `--compact` | Gives the same answers. | Run `--compact` again. |

After `--recover` the update is done, so do not repeat it. Any other `update-db` operation also completes it first.

Some consequences:

- The database directory needs free space for a second copy of the Parquet files that change. In the worst case (`--remove-samples`, or adding BED-based samples to a database built with `--min-covered`) that is all of `variants/`.
- Only one update can run at a time. A second one fails with `Another update is running`.
- Each operation of a combined command, and each manifest, is a separate update. If the second one fails, the first stays applied.
- A `Database` object that was open during an update made by another process raises `InterruptedUpdateError` in the next query. Open the database again. A `query`, `dump` or `annotate` that was running fails in the same way: discard its output and repeat it. `--compact` does not cause this.

!!! warning "Updates interrupted with 0.8.0 or earlier"
    Those releases could leave calls of samples that were never registered, and the next samples added inherited them. `--add-samples` now looks for such calls in the whole database first, and refuses to continue until `afquery update-db --db ./db/ --compact` removes them. If samples were already added afterwards with an older release, create the database again.

---

## Database Version

By default, the version label auto-increments (e.g., `1.0` → `2.0`). Set a custom version:

```bash
afquery update-db \
  --db ./db/ \
  --add-samples new_samples.tsv \
  --db-version 2026.03
```

---

## View Changelog

Every update operation is logged. View the history:

```bash
afquery info --db ./db/ --changelog
```

Example output:
```
v1.0  2026-01-15  create   1371 samples added
v2.0  2026-02-01  add       42 samples added
v2.0  2026-02-15  remove     3 samples removed
v3.0  2026-03-01  compact   compacted after removal
```

---


## Update Sample Metadata

Correct a sample's `sex` or `phenotype_codes` without re-ingesting its VCF. Precomputed bitmaps are regenerated and the change is logged in the changelog.

### Single sample

```bash
# Change sex
afquery update-db --db ./db/ --update-sample SAMP_001 --set-sex female

# Replace phenotype codes (replaces ALL current codes)
afquery update-db --db ./db/ --update-sample SAMP_001 --set-phenotype "E11.9,I10"

# Change both fields in one command
afquery update-db --db ./db/ \
  --update-sample SAMP_001 \
  --set-sex female \
  --set-phenotype "E11.9,I10"
```

!!! note
    `--set-sex` does not read the VCF again. A heterozygous call on chrX outside the PARs, or on chrY, becomes a hemizygous carrier when the sample changes to male, while `create-db` would record it as a failed call. If there are many, remove the sample and add it again with the right sex.

### Batch update from TSV

Create a TSV file with a `sample_name`, `field`, `new_value` header. One change per row; the same sample can appear on multiple rows:

```
sample_name	field	new_value
SAMP_001	sex	female
SAMP_002	phenotype_codes	E11.9,I10
SAMP_003	sex	male
SAMP_003	phenotype_codes	C50
```

```bash
afquery update-db --db ./db/ --update-samples-file corrections.tsv
```

### Operator note

Attach a free-text note to every changelog entry created by the update:

```bash
afquery update-db --db ./db/ \
  --update-sample SAMP_001 \
  --set-phenotype "E11.9" \
  --operator-note "Corrected after clinical review 2026-03-19"
```

### Verify the change

```bash
# Inspect the changelog
afquery info --db ./db/ --changelog

# List samples to confirm new values
afquery info --db ./db/ --samples

# Query with the updated phenotype
afquery query --db ./db/ --locus chr1:925952 --phenotype E11.9
```

---

## Full Option Reference

See [CLI Reference → update-db](../reference/cli.md#update-db).

---

## Next Steps

- [Create a Database](create-database.md) — initial database creation from a manifest
- [Performance Tuning](../advanced/performance.md) — thread and memory configuration for the build phase
- [Multi-cohort Strategies](../advanced/multi-cohort-strategies.md) — organizing and versioning databases across cohorts
