# Performance Tuning

## Build Phase

The build phase is the most resource-intensive part of `create-db` and `update-db --add-samples`. It aggregates per-sample genotype data into Roaring Bitmap Parquet files.

### Key Options

| Option | Default | Effect |
|--------|---------|--------|
| `--build-threads` | all CPUs | Number of parallel DuckDB workers |
| `--build-memory` | `2GB` | Memory limit per worker |

### Memory Sizing

Each worker builds one 1-Mbp bucket at a time. The genotypes in a bucket grow with the cohort and the variant density, but the memory of a worker hardly does: a bucket with more genotypes than fit is copied to a temporary file and built a few positions at a time, and the bitmaps already built also go to temporary files. The result is the same file.

A part has up to 10 million genotypes, or fewer if `--build-memory` is under `2GB` (one per 200 bytes). The densest 1 Mbp of 100,000 simulated genomes has 147 million.

| Cohort (simulated genomes, chr22) | Peak per worker | Peak in total, 16 workers |
|-------------|------------------------|------|
| 100K samples, default `--build-memory` | 1.3 GB | 15 GB |

The default is enough for cohorts of any density we have measured, and more memory does not make the build faster. Raise `--build-memory` only if DuckDB reports `OutOfMemoryException`, which can happen if a single position has many millions of genotypes. On a machine with little memory, `512MB` also works, a little slower. Less than that saves nothing: a worker takes about 290 MB before it reads any genotype.

`--build-memory` needs a unit (`512MB`, `2GB`, `1.5GiB`) or a percentage of the memory of the machine for each worker (`5%`).

Before the build, the ingested samples are merged into one file per chromosome in a single process, with a limit of 8 GB whatever `--build-memory` says.

The temporary files are in `--tmp-dir`: the genotypes of all samples (15 GB for chr22 of 100,000 simulated genomes) and, while they are built, those of the buckets being split (about 4 GB with 16 workers, plus the bitmaps of each bucket, up to 2 GB per worker in the worst case with `--min-covered`).

`update-db` has no memory option and works in a single process:

- `--add-samples` splits the genotypes of the new samples in the same way. Adding 1,000 samples to 10,000 took 2.4 GB, and adding 5,000 to 1,000 about the same.
- `--remove-samples` and `--compact` load each 1-Mbp file whole, so their memory does grow with the cohort: about 1.8 GB with 10,000 samples of two kits and `--min-covered`. There the bitmap of samples without coverage takes up to 8 KB per variant and 65,536 samples.

### Thread Scaling

All 1-Mbp buckets across all chromosomes are discovered upfront and distributed to workers. With 52 cores and 2,500 buckets, all cores can run concurrently:

```bash
afquery create-db \
  --manifest manifest.tsv \
  --output-dir ./db/ \
  --genome-build GRCh38 \
  --build-threads 52
```

!!! note "Worker capping"
    Workers are capped to `min(--build-threads, n_buckets)` — if you have more threads than buckets, the excess workers are simply idle. Use `afquery info --db ./db/` to check the number of buckets after build.

Expected scaling (50K samples, 2,500 buckets, GRCh38):

| Cores | Build time | Speedup vs. 1 core |
|-------|-----------|-------------------|
| 1 | ~8 hours | 1× |
| 4 | ~2 hours | ~4× |
| 8 | ~1 hour | ~7× |
| 16 | ~30 min | ~14× |
| 32 | ~18 min | ~24× |
| 52 | ~13 min | ~38× |

Scaling is near-linear up to ~32 cores; beyond that, disk I/O contention limits further gains.

RAM required, at most: `build_threads × build_memory`, or 8 GB if that is more. Small cohorts need much less.

```bash
# 16 threads × 2GB = up to 32 GB
afquery create-db ... --build-threads 16

# 16 threads × 1GB = up to 16 GB
afquery create-db ... --build-threads 16 --build-memory 1GB
```

### Ingest Phase

The `--threads` option (distinct from `--build-threads`) controls VCF parsing parallelism. It uses `ProcessPoolExecutor`, each process reading one sample at a time. Set to the number of I/O-bound cores available. It also limits the later phases: the build never runs more than `--threads` workers, whatever `--build-threads` says.

```bash
afquery create-db ... --threads 32 --build-threads 16
```

---

## Query Phase

### Query Execution Path

```mermaid
graph TD
    A["Query Request<br/>chr1:925952"]
    B["Open DuckDB<br/>connection"]
    C["Locate Parquet<br/>bucket_0.parquet"]
    D["Read rows<br/>matching pos"]
    E["Deserialize<br/>bitmaps"]
    F["Bitmap AND<br/>with eligible<br/>sample set"]
    G["Compute<br/>AC/AN/AF"]
    H["Result<br/>~10-100 ms"]

    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G
    G --> H

    style A fill:#e3f2fd
    style B fill:#fff3e0
    style C fill:#e8f5e9
    style D fill:#e8f5e9
    style E fill:#f3e5f5
    style F fill:#f3e5f5
    style G fill:#fff3e0
    style H fill:#c8e6c9
``` 

### Sub-100 ms Point Queries

Query performance for a typical 50K-sample cohort (see [Benchmarking](benchmarking.md) to measure these on your own database):

| Query type | Cold (first call) | Warm (cached) |
|------------|-------------------|---------------|
| Point query | < 100 ms | ~10 ms |
| Region (1 Mbp) | ~300 ms | ~50 ms |
| Batch (100 variants) | ~200 ms | ~20 ms |

### DuckDB Connection

AFQuery opens a **fresh DuckDB connection per query call** and closes it before return. This is intentional for thread safety — connections are not reused. If you are calling `db.query()` in a tight loop, the per-connection overhead (~5 ms) may become significant.

A point query uses one DuckDB thread. Region and batch queries, which may read many files, use up to 8.

For high-throughput batch workloads, use `db.query_batch()` or `db.query_region()` to amortize connection overhead over many variants.

### Cold vs Warm Queries

The first query on a chromosome reads Parquet data from disk into OS cache. Subsequent queries on the same chromosome benefit from the OS page cache. On systems with sufficient RAM, warm query times are order-of-magnitude faster.

To "warm up" a chromosome:
```python
# One region query to load the chromosome into OS cache
db.query_region("chr1", start=1, end=250_000_000)
```

---

## Annotation

### Thread Scaling

`afquery annotate` parallelizes variant annotation across `--threads` workers, each a process with a single thread. Scaling is near-linear up to the number of available cores:

```bash
# 4-core machine
afquery annotate --db ./db/ --input variants.vcf --output annotated.vcf --threads 4

# 32-core machine
afquery annotate --db ./db/ --input variants.vcf --output annotated.vcf --threads 32
```

Disk I/O is the bottleneck for very large VCFs on spinning disks. SSDs or NVMe storage are recommended for annotation workloads.

---

## Disk Usage Estimates

Parquet with Roaring Bitmap encoding is very compact:

| Scenario | Estimate |
|----------|----------|
| Storage per variant per sample | ~2 bytes |
| 50K samples, 100M variants | ~10 TB |
| 1K samples, 10M variants | ~20 GB |

Actual disk usage depends on variant density and carrier rates. Rare variants (low AC) compress better than common variants.

---

## Memory at Query Time

Query memory is very low:

- **Bitmap operations**: only the relevant bitmaps are loaded from Parquet (~64 KB per variant at 50K samples)
- **No full chromosome load**: DuckDB reads only the specific rows matching the query position
- **Capture index**: one small interval tree per WES technology loaded at `Database.__init__`

Typical query-time RAM: < 500 MB regardless of cohort size, with a few capture kits.

Time and memory grow with the number of technologies and the size of their BEDs, most of all in `annotate` and `dump`, where each worker process loads every capture index. Thousands of BEDs the size of an exome, as with one BED per sample, can need hundreds of GB. Use one technology per capture kit, and fewer `--threads` if memory runs short.

---

## Profiling

Enable verbose output to see per-step timings (available on `annotate`, `dump`, `create-db`, and `update-db`):

```bash
afquery annotate --db ./db/ --input variants.vcf --output annotated.vcf --verbose
```

---

## Next Steps

- [Benchmarking](benchmarking.md) — measure and track query performance on your database
- [Create a Database](../guides/create-database.md) — build options including `--build-threads` and `--build-memory`
- [Pipeline Integration](pipeline-integration.md) — thread configuration in Nextflow and Snakemake workflows