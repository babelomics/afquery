# Manifest Format

The manifest is a tab-separated (TSV) file that describes your sample cohort. It is the primary input to `afquery create-db` and `afquery update-db --add-samples`.

---

## Column Specification

| Column | Required | Type | Description |
|--------|----------|------|-------------|
| `sample_name` | Yes | string | Unique identifier for the sample. Must be unique across the entire database. |
| `vcf_path` | Yes | string | Absolute or relative path to the single-sample VCF file (plain or `.gz`). |
| `sex` | Yes | `male` \| `female` | Biological sex. Used for ploidy-aware AN computation on sex chromosomes. |
| `tech_name` | Yes | string | Sequencing technology name (e.g., `wgs`, `wes_v1`, `capture_kit_A`). Case-sensitive. |
| `phenotype_codes` | Yes | string | Comma-separated phenotype codes for this sample (arbitrary strings, e.g., `E11.9,control`). |
| `padding_bp` | No | integer ≥ 0 | Margin in bp added to each side of the capture regions, for this sample only. Empty or missing means `0`. See [Padding Capture Regions](#padding-capture-regions). |

---

## Example

```tsv
sample_name	vcf_path	sex	tech_name	phenotype_codes
SAMP_001	/data/vcfs/SAMP_001.vcf.gz	female	wgs	E11.9,I10
SAMP_002	/data/vcfs/SAMP_002.vcf.gz	male	wgs	E11.9
SAMP_003	/data/vcfs/SAMP_003.vcf.gz	female	wes_v1	I10
SAMP_004	/data/vcfs/SAMP_004.vcf.gz	male	wes_v1	control
SAMP_005	/data/vcfs/SAMP_005.vcf.gz	female	wgs	E11.9,I10,N18.3
```

!!! note "Header row required"
    The first row must be the header with exactly these column names. Only `padding_bp` can be left out.

---

## Phenotype Codes

!!! info "Naming map"
    The manifest column is `phenotype_codes` (plural, comma-separated). The CLI flag is `--phenotype` (singular, repeatable). In documentation text, "phenotype codes" refers to the values stored in this field.

The `phenotype_codes` column accepts **any arbitrary strings** — there is no required ontology. Common choices include:

- ICD-10 disease codes (e.g., `E11.9`, `I10`, `N18.3`)
- HPO phenotype terms (e.g., `HP:0001250`)
- Custom project tags (e.g., `control`, `pilot`, `high_coverage_wgs`)
- Population or batch labels (e.g., `EUR`, `batch_2023`)
- Technology subgroups (e.g., `panel_v1`, `panel_v2`)

Multiple codes per sample can be provided (comma-separated, no spaces)
Every sample needs at least one code. An empty cell stops the build with `phenotype_codes is empty for sample '...'`. Use a generic tag such as `control` for samples with no phenotype.


!!! important phenotype filtering
    `phenotype_codes` are stored as-is and matched exactly in queries (case-sensitive)

---

## Technology Names

- Technology names are arbitrary strings — use whatever is meaningful for your cohort
- Common conventions: `wgs`, `wes_v1`, `wes_v2`, `capture_twist_v2`

!!! note "WGS is case-insensitive"
    The technology name `WGS` is matched case-insensitively: `wgs`, `WGS`, `Wgs` are all recognized as whole-genome sequencing (no BED file required). All other technology names are case-sensitive and must match exactly between the manifest and the `--tech` query filter.

- **WGS technologies** (no BED file): all positions are always eligible
- **WES technologies** (with BED file): coverage is determined by `<tech>.bed` in `--bed-dir`

!!! warning "Many BED files"
    Samples captured with the same regions should share one `tech_name`. A BED for each sample is possible, but `annotate` and `dump` then take much more time and memory: with thousands of BEDs the size of an exome, the memory can exceed that of a large server.

!!! important "WES BED files"
    For any technology that is not WGS, you must provide a BED file named `<tech>.bed` in
    the `--bed-dir` directory. If the file is not found, AFQuery aborts with an error before
    any ingestion begins:

    ```
    ManifestError: BED file not found for technology 'WES_kit_A': '/path/to/WES_kit_A.bed'
    ```

    To resolve this, either supply the correct BED file or rename the technology to `WGS`
    in the manifest (no BED file required for WGS).

---

## BED File Format

BED files for WES capture regions must be:

- Plain text, not compressed with gzip
- **0-based, half-open** coordinates (standard BED format)
- Tab-separated with at least 3 columns: `chrom`, `start`, `end`
- With or without header lines: comments (`#`) and `browser` and `track` lines, as in Agilent files, are ignored
- Free of other lines: one that is neither a region nor a header line (a missing or misspelled coordinate, spaces instead of tabs) stops the build with its line number. Only the first line may hold column names. Quotes are read as ordinary text
- Chromosome names matching your VCF style (`chr1` or `1`)
- Named `<tech_name>.bed` (exact match to the `tech_name` column in the manifest)

---

## Padding Capture Regions

Callers often report variants in the flanks of the capture targets. The optional `padding_bp` column widens the regions of the kit BED by that many bases on each side. A padded sample is eligible there and counts in AN.

The margin belongs to the sample, not to the kit. Samples of one kit can have different margins, for example when sequencing batches cover the flanks differently.

```tsv
sample_name	vcf_path	sex	tech_name	phenotype_codes	padding_bp
S01	vcfs/S01.vcf	female	wgs	control	
S02	vcfs/S02.vcf	male	wgs	control	
S03	vcfs/S03.vcf	female	wes_v1	control	
S04	vcfs/S04.vcf	male	wes_v1	control	0
S05	vcfs/S05.vcf	female	wes_v1	control	100
S06	vcfs/S06.vcf	male	wes_v1	control	100
S07	vcfs/S07.vcf	female	wes_v2	control	
S08	vcfs/S08.vcf	male	wes_v2	control	
```

Here both kits have one region, `chr1 1000 2000`. Position 2050 is 50 bp past its end, so only the two WGS samples and the two samples with `padding_bp=100` are eligible:

```bash
afquery query --db ./db/ --locus chr1:1500
afquery query --db ./db/ --locus chr1:2050
```

```
chr1:1500 A>G  AC=4  AN=16  AF=0.2500  AC_REF=12  n_eligible=8  N_HET=2  N_HOM_ALT=1  N_HEMI=0  N_HOM_REF=5  N_FAIL=0  N_NO_COVERAGE=0
chr1:2050 C>T  AC=2  AN=8  AF=0.2500  AC_REF=6  n_eligible=4  N_HET=2  N_HOM_ALT=0  N_HEMI=0  N_HOM_REF=2  N_FAIL=0  N_NO_COVERAGE=0
```

Rules:

- The value is a whole number from 0 to 250000000.
- WGS samples have no capture regions, so a value above 0 is an error:
  ```
  Error: Line 2: padding_bp 10 is not valid for 'wgs', which has no capture regions; leave it empty or use 0
  ```
- The column name must be exactly `padding_bp`. A similar one, such as `padding`, is ignored with a warning.
- The stored capture regions are those of the BED. The margin is applied when querying.

!!! warning "Older releases"
    A database with padded samples cannot be queried with afquery 0.8.0 or earlier. Do not update it with those releases either: they may run without an error and ignore the margins. See [Update a Database](update-database.md#padding-of-new-samples).

---

## Common Mistakes

| Mistake | Effect | Fix |
|---------|--------|-----|
| Spaces instead of tabs | Parse error | Use `\t` (Tab key) as separator |
| Duplicate `sample_name` | Ingest error | Each sample must have a unique name |
| `padding_bp` above 0 on a WGS sample | Manifest error | Leave the cell empty or use `0` |
| Wrong sex value | Silent error (no ploidy adjustment) | Use exactly `male` or `female` |
| Spaces in phenotype (`E11.9, I10`) | Code `" I10"` stored with leading space | Use `E11.9,I10` (no spaces) |
| Relative VCF path from wrong CWD | File not found error | Use absolute paths or run from the correct directory |

---

## Next Steps

- [Create a Database](create-database.md) — use the manifest to build the AFQuery database
- [Key Concepts](../getting-started/concepts.md) — phenotype code model and metadata filtering
- [Sample Filtering](sample-filtering.md) — how phenotype codes translate to query filters
