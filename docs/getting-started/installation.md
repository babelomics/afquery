# Installation

## Requirements

- Python 3.10 or later
- For the build phase (`create-db`): up to 2 GB RAM per worker, and 8 GB in total at least for large cohorts (see [Performance Tuning](../advanced/performance.md))

---

## pip

```bash
pip install afquery
```

To install the latest development version directly from GitHub:

```bash
pip install git+https://github.com/babelomics/afquery.git
```

---

## conda / mamba (bioconda)

```bash
conda install bioconda::afquery
```

Or with mamba (faster):

```bash
mamba install bioconda::afquery
```


---

## Docker

Official images are published to [GitHub Container Registry](https://github.com/babelomics/afquery/pkgs/container/afquery) for every release.

```bash
docker pull ghcr.io/babelomics/afquery:latest
```

Run the CLI by mounting a local directory with your database:

```bash
docker run --rm \
  -v /path/to/db:/db \
  ghcr.io/babelomics/afquery:latest \
  query --db /db --locus chr1:925952 --phenotype E11.9
```

!!! note
    Images are available for `linux/amd64` and `linux/arm64`. The `latest` tag always points to the most recent stable release.

---

## From Source

```bash
git clone https://github.com/babelomics/afquery.git
cd afquery
pip install -e .
```

To also install documentation dependencies:

```bash
pip install -e ".[docs]"
```

---

## Optional: Documentation Dependencies

If you want to build or serve the documentation locally:

```bash
pip install -e ".[docs]"
mkdocs serve
```

---

## Next Steps

- [VCF Preprocessing](preprocessing.md) — normalize and prepare VCFs before ingestion
- [5-Min Quickstart](quickstart.md) — build your first database and run queries
- [Key Concepts](concepts.md) — understand the bitmap index, manifest, and metadata model
