import glob as glob_module
import heapq
import itertools
import json
import logging
import os
import shutil
import sqlite3
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Iterator

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from pyroaring import BitMap

from .. import storage
from ..bitmaps import deserialize, serialize, build_phenotype_bitmaps, build_sex_bitmaps, build_tech_bitmaps
from ..capture import CaptureIndex, has_sample_padding, load_sample_padding
from ..constants import VALID_GENOME_BUILDS
from ..models import AfqueryWarning, Sample, Technology
from .build import _make_table, _passes_quality, _scratch, get_chroms_in_temp_files
from .columns import PARQUET_SCHEMA, VariantColumns
from .genotypes import iter_variants
from .ingest import ingest_all
from .manifest import parse_manifest
from .regions import build_capture_indices
from .transaction import (
    StagedUpdate, UpdateError, exclusive_access, recover_update, replacing, staged_update,
)

logger = logging.getLogger(__name__)

_PARALLEL_SCAN_BYTES = 50_000_000

# A variant with the calls of the samples being added: pos, ref, alt and its het, hom,
# fail and quality_pass bitmaps
NewRow = tuple[int, str, str, BitMap, BitMap, BitMap, BitMap]

EMPTY = serialize(BitMap())
NO_CALLS = [EMPTY] * 5


@dataclass
class CheckResult:
    severity: str   # 'error' | 'warning' | 'info'
    message: str


# ---- Internal helpers ----

def _read_manifest(db_dir: str) -> dict:
    path = os.path.join(db_dir, "manifest.json")
    with open(path) as f:
        return json.load(f)


def _bump_version(version: str) -> str:
    """Auto-increment the last numeric component of a version string."""
    parts = version.split(".")
    if parts and parts[-1].isdigit():
        parts[-1] = str(int(parts[-1]) + 1)
        return ".".join(parts)
    return version + ".1"


def _update_manifest(
    db_dir: str,
    sample_count: int,
    next_sample_id: int | None = None,
    db_version: str | None = None,
    out_path: str | os.PathLike | None = None,
) -> None:
    """Rewrite manifest.json, or write the new version to ``out_path``."""
    path = os.path.join(db_dir, "manifest.json")
    try:
        with open(path) as f:
            manifest = json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        manifest = {}
    manifest["sample_count"] = sample_count
    manifest["updated_at"] = datetime.now(timezone.utc).isoformat()
    if next_sample_id is not None:
        manifest["next_sample_id"] = next_sample_id
    if db_version is not None:
        manifest["db_version"] = db_version
    if out_path is not None:
        with open(out_path, "w") as f:
            json.dump(manifest, f, indent=2)
        return
    with replacing(path) as tmp_path, open(tmp_path, "w") as f:
        json.dump(manifest, f, indent=2)


def _get_next_sample_id(con: sqlite3.Connection) -> int:
    row = con.execute("SELECT MAX(sample_id) FROM samples").fetchone()
    return 0 if row[0] is None else row[0] + 1


def _get_next_tech_id(con: sqlite3.Connection) -> int:
    row = con.execute("SELECT MAX(tech_id) FROM technologies").fetchone()
    return 0 if row[0] is None else row[0] + 1


def store_sample_padding(con: sqlite3.Connection, samples: list[Sample]) -> None:
    """Record the padding of samples already inserted.

    The column is added only for the first padded sample, so a database that does not
    use padding keeps the schema older releases know.
    """
    padded = [(s.padding_bp, s.sample_id) for s in samples if s.padding_bp > 0]
    if not padded:
        return
    if not has_sample_padding(con):
        # sqlite3 opens no transaction for DDL on its own. Without one the new column
        # would survive the rollback of an update that fails later.
        if not con.in_transaction:
            con.execute("BEGIN")
        con.execute("ALTER TABLE samples ADD COLUMN padding_bp INTEGER NOT NULL DEFAULT 0")
    con.executemany("UPDATE samples SET padding_bp = ? WHERE sample_id = ?", padded)


def _warn_if_bed_differs(bed_path: str, tech_name: str, index_path: str) -> None:
    """Warn if a BED has other regions than those stored for its technology.

    The stored regions always win. They are compared, rather than the paths, because
    the registered BED may since have been moved or edited in place.
    """
    try:
        same = CaptureIndex.load(index_path).same_regions(CaptureIndex.from_bed(bed_path))
    except Exception as exc:
        # The BED of an existing technology is not used, so it cannot fail the update
        warnings.warn(
            f"Could not compare {bed_path} with the capture regions stored for technology "
            f"{tech_name!r} ({type(exc).__name__}: {exc}). The stored regions are kept.",
            AfqueryWarning, stacklevel=3,
        )
        return
    if not same:
        warnings.warn(
            f"{bed_path} differs from the capture regions stored for technology "
            f"{tech_name!r}. The BED is ignored and the stored regions also apply to "
            "the new samples. If they were captured with other regions, add them under a "
            "new tech_name.",
            AfqueryWarning, stacklevel=3,
        )


def _regenerate_precomputed_bitmaps(con: sqlite3.Connection) -> None:
    samples_rows = con.execute(
        "SELECT sample_id, sample_name, sex, tech_id FROM samples"
    ).fetchall()
    samples = [Sample(r[0], r[1], r[2], r[3]) for r in samples_rows]

    phenotype_pairs = con.execute(
        "SELECT sample_id, phenotype_code FROM sample_phenotype"
    ).fetchall()

    con.execute("DELETE FROM precomputed_bitmaps")

    for sex, bm in build_sex_bitmaps(samples).items():
        con.execute(
            "INSERT INTO precomputed_bitmaps VALUES (?, ?, ?)",
            ("sex", sex, serialize(bm)),
        )

    for code, bm in build_phenotype_bitmaps(phenotype_pairs).items():
        con.execute(
            "INSERT INTO precomputed_bitmaps VALUES (?, ?, ?)",
            ("phenotype", code, serialize(bm)),
        )

    for tech_id, bm in build_tech_bitmaps(samples).items():
        con.execute(
            "INSERT INTO precomputed_bitmaps VALUES (?, ?, ?)",
            ("tech", str(tech_id), serialize(bm)),
        )


def _bitmap_ids(column: pa.ChunkedArray) -> BitMap:
    """Every sample_id with a bit in a column of bitmaps."""
    # Most rows repeat a bitmap of one sample or none, so far fewer are decoded
    return BitMap.union(BitMap(), *(deserialize(b) for b in pc.unique(column).to_pylist() if b))


def _stored_sample_ids(parquet_file: str | os.PathLike) -> BitMap:
    """Every sample_id with a bit in any bitmap of a Parquet file."""
    file = pq.ParquetFile(parquet_file)
    ids = BitMap()
    for name in file.schema_arrow.names:
        if name.endswith("_bitmap"):
            ids |= _bitmap_ids(file.read([name], use_threads=False)[name])
    return ids


def _refuse_unregistered_calls(db_dir: str, first_new_id: int, threads: int) -> None:
    """Raise UpdateError if any stored call has a sample_id not assigned yet.

    Releases up to 0.8.0 left them when an update was interrupted, and the samples about
    to be added would inherit them. The whole database is read, not only the files that
    the new samples touch: the calls can be anywhere. It takes about a tenth of the time
    of merging into the same files.
    """
    files = [str(p) for p in storage.iter_variant_parquets(os.path.join(db_dir, "variants"))]
    # Starting the processes takes longer than reading a small database
    if threads > 1 and sum(map(os.path.getsize, files)) > _PARALLEL_SCAN_BYTES:
        with ProcessPoolExecutor(min(threads, len(files))) as pool:
            stored = list(pool.map(_stored_sample_ids, files))
    else:
        stored = [_stored_sample_ids(f) for f in files]
    for path, ids in zip(files, stored):
        if ids and ids.max() >= first_new_id:
            raise UpdateError(
                f"{path} holds calls of samples that are not in the database, left by an "
                "update that an older release did not finish. Remove them with "
                f"'afquery update-db --db {db_dir} --compact' and add the samples again."
            )


def _read_variants(path: str | os.PathLike) -> pa.Table:
    """A file of variants, with an empty bitmap in the columns an older release lacks."""
    table = pq.read_table(path)
    empty = pa.scalar(EMPTY, type=pa.large_binary())
    return pa.table(
        [table[f.name].cast(f.type) if f.name in table.schema.names
         else pa.repeat(empty, len(table)) for f in PARQUET_SCHEMA],
        schema=PARQUET_SCHEMA,
    )


def _merge_rows_into_file(
    out_path: str,
    new_rows: list[NewRow],
    row_group_size: int,
    staged: StagedUpdate,
) -> tuple[int, int]:
    """Merge pre-aggregated rows into one Parquet file, staging its new version.

    `out_path` is a flat per-chromosome file or a single bucket; the read, merge,
    sort and write are identical either way. Rows without new calls stay as they are.

    Returns (new_variants, updated_variants).
    """
    if not new_rows:
        return (0, 0)

    # Only the rows that may change are handled one by one, and an update touches few
    # of the variants of a file
    stored = _read_variants(out_path) if os.path.exists(out_path) else PARQUET_SCHEMA.empty_table()
    positions = pa.array({row[0] for row in new_rows}, type=pa.uint32())
    touched = pc.is_in(stored["pos"], value_set=positions)
    kept, stored = stored.filter(pc.invert(touched)), stored.filter(touched)

    columns = [stored[name].to_pylist() for name in PARQUET_SCHEMA.names]
    # (pos, ref, alt) -> its serialized bitmaps, in the order of the schema
    rows = {key: list(bitmaps) for key, bitmaps in zip(zip(*columns[:3]), zip(*columns[3:]))}

    new_variants = 0
    updated_variants = 0

    for pos, ref, alt, *added in new_rows:
        key = (pos, ref, alt)
        if key in rows:
            rows[key] = _add_calls(rows[key], added)
            updated_variants += 1
        else:
            rows[key] = _add_calls(NO_CALLS, added)
            new_variants += 1

    # Sorted by (pos, alt). All the rows of a position are on the same side, so the
    # two sides are put together by position alone.
    keys = sorted(rows, key=lambda k: (k[0], k[2]))
    table = _make_table(*zip(*keys), *zip(*(rows[k] for k in keys)))
    if len(kept):
        table = pa.concat_tables([kept, table])
        table = table.take(pc.sort_indices(table["pos"])).combine_chunks()

    pq.write_table(table, staged.path_for(out_path), row_group_size=row_group_size)

    return (new_variants, updated_variants)


def _add_calls(bitmaps: list[bytes], added: list[BitMap]) -> list[bytes]:
    """The serialized bitmaps of a variant with the calls of new samples."""
    het, hom, fail, filtered, quality_pass = bitmaps
    return [
        *(serialize(deserialize(old) | new) if new else old
          for old, new in zip((het, hom, fail), added)),
        filtered,
        serialize(deserialize(quality_pass) | added[3]) if added[3] else quality_pass,
    ]


def _stored_rows(path: str) -> Iterator[tuple[int, str, str, list[bytes]]]:
    """Rows of a file of variants with their bitmaps, reading a few at a time."""
    file = pq.ParquetFile(path)
    present = set(file.schema_arrow.names)
    for batch in file.iter_batches(batch_size=1000, use_threads=False):
        columns = [
            batch[name].to_pylist() if name in present else itertools.repeat(EMPTY)
            for name in PARQUET_SCHEMA.names
        ]
        for pos, ref, alt, *bitmaps in zip(*columns):
            yield pos, ref, alt, bitmaps


def _pos_alt(row: tuple) -> tuple[int, str]:
    return row[0], row[2]


def _merge_and_recompute_file(
    out_path: str,
    new_rows: Iterable[NewRow],
    min_covered: int,
    wes_tech_bitmaps: dict[int, BitMap],
    row_group_size: int,
    staged: StagedUpdate,
    work_dir: str,
) -> tuple[int, int]:
    """Like `_merge_rows_into_file`, and compute filtered_bitmap again in every row.

    It depends on the whole cohort, so adding samples can change any row, and also the
    files of an affected chromosome that received no new data. Without `new_rows` the
    file is rewritten only if some bitmap changes.

    These files can be much larger in memory than on disk, so both sides are read a few
    rows at a time. `new_rows` are sorted by (pos, alt), and `work_dir` is an existing
    directory for temporary files.
    """
    stored: Iterable[tuple] = ()
    if os.path.exists(out_path):
        stored = _stored_rows(out_path)
        keys = pq.read_table(out_path, columns=["pos", "alt"])
        keys = list(zip(keys["pos"].to_pylist(), keys["alt"].to_pylist()))
        if any(a > b for a, b in itertools.pairwise(keys)):  # not expected, but cheap to check
            stored = sorted(stored, key=_pos_alt)
        del keys

    dirty = False
    new_variants = 0
    updated_variants = 0
    with VariantColumns(work_dir) as columns:
        rows = heapq.merge(stored, new_rows, key=_pos_alt)
        for (pos, alt), same_alt in itertools.groupby(rows, key=_pos_alt):
            by_ref: dict[str, list[bytes]] = {}
            for _, ref, _, *rest in same_alt:  # those stored come first
                if len(rest) == 1:
                    by_ref[ref] = rest[0]
                    continue
                dirty = True
                if ref in by_ref:
                    updated_variants += 1
                else:
                    new_variants += 1
                by_ref[ref] = _add_calls(by_ref.get(ref, NO_CALLS), rest)
            for ref, row in by_ref.items():
                het, hom, fail, old_filt, qp = map(deserialize, row)
                carrier_set = het | hom | fail
                new_filt = BitMap()
                for tech_bm in wes_tech_bitmaps.values():
                    if len(qp & tech_bm) < min_covered:
                        new_filt |= tech_bm - carrier_set
                if new_filt != old_filt:
                    dirty = True
                    row = [*row[:3], serialize(new_filt), row[4]]
                columns.append(pos, ref, alt, row)

        # Nothing moved: leave the file alone. Only reachable without new rows.
        if dirty:
            columns.write(staged.path_for(out_path), row_group_size)
    return (new_variants, updated_variants)


def _merge_chromosome_parquet(
    chrom: str,
    db_dir: str,
    update_tmp_dir: str,
    staged: StagedUpdate,
    row_group_size: int = 100_000,
    coverage_filter: dict | None = None,
    wes_tech_bitmaps: dict[int, BitMap] | None = None,
    layout: str | None = None,
    threads: int | None = None,
) -> tuple[int, int]:
    """Merge new temp files into a chromosome's variant store, staging the result.

    Returns (new_variants, updated_variants).

    Writes into whichever layout the chromosome already uses; `layout` decides
    for a chromosome new to the database, and defaults to what create-db
    produces. For Phase 2 DBs (coverage_filter active) also merges
    quality_pass_bitmap and recomputes filtered_bitmap using manifest thresholds
    and current WES tech bitmaps.
    """
    variants_dir = os.path.join(db_dir, "variants")

    # Check if there are any new temp files
    parquet_files = glob_module.glob(os.path.join(update_tmp_dir, "sample_*.parquet"))
    if not parquet_files:
        return (0, 0)

    # Detect whether new temp files include quality columns (dp/gq/qual).
    # Old test fixtures may not include them; legacy ingest didn't either.
    new_has_quality = False
    try:
        sample_schema = pq.read_schema(parquet_files[0])
        new_has_quality = (
            "dp" in sample_schema.names
            and "gq" in sample_schema.names
            and "qual" in sample_schema.names
        )
    except Exception:
        new_has_quality = False

    coverage_filter = coverage_filter or {}
    min_dp = coverage_filter.get("min_dp", 0)
    min_gq = coverage_filter.get("min_gq", 0)
    min_qual = coverage_filter.get("min_qual", 0.0)
    min_covered = coverage_filter.get("min_covered", 0)
    has_phase2 = (min_dp > 0 or min_gq > 0 or min_qual > 0 or min_covered > 0)

    # filtered_bitmap is (tech_bm - carrier_set) row by row, so enlarging a WES
    # tech changes it at every row of the database, not only where the new rows
    # landed. A chromosome that received nothing still has to be revisited.
    recompute_phase2 = bool(has_phase2 and wes_tech_bitmaps and min_covered > 0)

    def new_rows(work_dir: str) -> Iterator[NewRow]:
        glob_pattern = os.path.join(update_tmp_dir, "sample_*.parquet").replace("'", "''")
        for pos, ref, alt, sample_ids, gt_acs, filter_passes, *quality in iter_variants(
            glob_pattern, "WHERE chrom = ?", [chrom], work_dir,
            threads=threads, quality=new_has_quality,
        ):
            het_ids  = [sid for sid, ac, fp in zip(sample_ids, gt_acs, filter_passes) if ac == 1 and fp]
            hom_ids  = [sid for sid, ac, fp in zip(sample_ids, gt_acs, filter_passes) if ac == 2 and fp]
            fail_ids = [sid for sid, fp in zip(sample_ids, filter_passes) if not fp]

            # New quality_pass_ids (only if Phase 2 active)
            qp_ids: list[int] = []
            if has_phase2:
                dps, gqs, quals = quality or [[None] * len(sample_ids)] * 3
                qp_ids = [
                    sid for sid, ac, fp, dp, gq, qual in zip(
                        sample_ids, gt_acs, filter_passes, dps, gqs, quals
                    )
                    if ac > 0 and fp and _passes_quality(dp, gq, qual, min_dp, min_gq, min_qual)
                ]
            yield pos, ref, alt, BitMap(het_ids), BitMap(hom_ids), BitMap(fail_ids), BitMap(qp_ids)

    if layout is None:
        layout = storage.detect_layout(variants_dir)
    chrom_fmt = storage.chrom_layout(variants_dir, chrom, layout)

    total_new = 0
    total_updated = 0
    with _scratch(os.path.join(update_tmp_dir, f"merge_{chrom}")) as work_dir:

        def merge(path: Path, rows: Iterable[NewRow]) -> None:
            nonlocal total_new, total_updated
            if recompute_phase2:
                n, u = _merge_and_recompute_file(
                    str(path), rows, min_covered, wes_tech_bitmaps, row_group_size, staged, work_dir)
            else:
                n, u = _merge_rows_into_file(str(path), list(rows), row_group_size, staged)
            total_new += n
            total_updated += u

        if chrom_fmt == storage.FLAT:
            merge(storage.flat_path(variants_dir, chrom), new_rows(work_dir))
            return (total_new, total_updated)

        # The new rows come sorted by position, so only those of one bucket are held
        merged: set[int] = set()
        for bid, rows in itertools.groupby(new_rows(work_dir), key=lambda row: storage.bucket_id(row[0])):
            merge(storage.bucket_path(variants_dir, chrom, bid), rows)
            merged.add(bid)

        if recompute_phase2:
            # Buckets with no new data must still be revisited, or their
            # N_NO_COVERAGE goes stale and the added samples read as hom-ref there.
            for bid in set(storage.existing_bucket_ids(variants_dir, chrom)) - merged:
                merge(storage.bucket_path(variants_dir, chrom, bid), ())

    return (total_new, total_updated)


def _clear_bits_from_parquet(
    parquet_file: str, removal_ids: BitMap, staged: StagedUpdate,
) -> None:
    """Clear removal_ids bits from het/hom/fail/filtered/quality_pass bitmaps. Stages a new version if dirty."""
    table = pq.read_table(parquet_file)
    has_phase2 = (
        "filtered_bitmap" in table.schema.names
        and "quality_pass_bitmap" in table.schema.names
    )
    dirty = False

    new_het_list = []
    new_hom_list = []
    new_fail_list = []
    new_filtered_list = []
    new_quality_pass_list = []

    for i in range(len(table)):
        het_bm = deserialize(table["het_bitmap"][i].as_py())
        hom_bm = deserialize(table["hom_bitmap"][i].as_py())
        fail_bm = deserialize(table["fail_bitmap"][i].as_py())
        if has_phase2:
            filt_bm = deserialize(table["filtered_bitmap"][i].as_py())
            qp_bm = deserialize(table["quality_pass_bitmap"][i].as_py())
        else:
            filt_bm = BitMap()
            qp_bm = BitMap()

        combined = het_bm | hom_bm | fail_bm | filt_bm | qp_bm
        if removal_ids & combined:
            het_bm = het_bm - removal_ids
            hom_bm = hom_bm - removal_ids
            fail_bm = fail_bm - removal_ids
            filt_bm = filt_bm - removal_ids
            qp_bm = qp_bm - removal_ids
            dirty = True

        new_het_list.append(serialize(het_bm))
        new_hom_list.append(serialize(hom_bm))
        new_fail_list.append(serialize(fail_bm))
        new_filtered_list.append(serialize(filt_bm))
        new_quality_pass_list.append(serialize(qp_bm))

    if not dirty:
        return

    new_table = pa.table(
        {
            "pos":                 table["pos"],
            "ref":                 table["ref"],
            "alt":                 table["alt"],
            "het_bitmap":          pa.array(new_het_list,          type=pa.large_binary()),
            "hom_bitmap":          pa.array(new_hom_list,          type=pa.large_binary()),
            "fail_bitmap":         pa.array(new_fail_list,         type=pa.large_binary()),
            "filtered_bitmap":     pa.array(new_filtered_list,     type=pa.large_binary()),
            "quality_pass_bitmap": pa.array(new_quality_pass_list, type=pa.large_binary()),
        },
        schema=PARQUET_SCHEMA,
    )

    pq.write_table(new_table, staged.path_for(parquet_file))


# ---- Public functions ----

def parse_updates_tsv(path: str) -> list[dict]:
    """Parse a metadata-update TSV file into a list of update dicts.

    The file must have a header row with columns ``sample_name``, ``field``,
    and ``new_value`` (tab-separated).  Each subsequent row describes one
    field change for one sample.

    Args:
        path: Path to the TSV file.

    Returns:
        List of dicts with keys ``sample_name``, ``field``, and
        ``new_value``.

    Raises:
        UpdateError: If required columns are missing.
    """
    updates: list[dict] = []
    with open(path, encoding="utf-8-sig") as fh:
        header: list[str] | None = None
        for raw_line in fh:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if header is None:
                header = [p.strip() for p in parts]
                required = {"sample_name", "field", "new_value"}
                missing = required - set(header)
                if missing:
                    raise UpdateError(
                        f"TSV file {path!r} missing required columns: "
                        f"{', '.join(sorted(missing))}. "
                        f"Expected header: sample_name<TAB>field<TAB>new_value"
                    )
                continue
            row = dict(zip(header, parts))
            updates.append(
                {
                    "sample_name": row.get("sample_name", "").strip(),
                    "field": row.get("field", "").strip(),
                    "new_value": row.get("new_value", "").strip(),
                }
            )
    return updates


def update_sample_metadata(
    db_dir: str,
    updates: list[dict],
    operator_note: str | None = None,
) -> list[dict]:
    """Update ``sex`` and/or ``phenotype_codes`` for one or more samples.

    This is a non-destructive metadata correction that does **not** require
    re-ingesting VCF files.  All changes are recorded in the ``changelog``
    table and precomputed bitmaps are regenerated atomically.

    Args:
        db_dir: Path to the database directory.
        updates: List of dicts, each with keys:

            - ``sample_name`` (str): Name of the sample to update.
            - ``field`` (str): Field to change — ``"sex"`` or
              ``"phenotype_codes"``.
            - ``new_value`` (str): New value.  For ``"sex"``, must be
              ``"male"`` or ``"female"``.  For ``"phenotype_codes"``, a
              comma-separated string of codes that *replaces* all current
              codes for the sample.

        operator_note: Optional free-text note appended to every changelog
            entry created by this call.

    Returns:
        List of changelog entry dicts (one per field change), each containing
        ``sample``, ``field``, ``old``, and ``new`` keys.

    Raises:
        UpdateError: If a sample name is not found, a field name is invalid,
            a sex value is not ``"male"`` or ``"female"``, or
            ``phenotype_codes`` resolves to an empty list.
    """
    _VALID_FIELDS = {"sex", "phenotype_codes"}
    _VALID_SEX = {"male", "female"}

    if not updates:
        return []

    with exclusive_access(db_dir) as con:
        manifest = _read_manifest(db_dir)
        existing_samples: dict[str, int] = {
            r[0]: r[1]
            for r in con.execute(
                "SELECT sample_name, sample_id FROM samples"
            ).fetchall()
        }

        # --- Validation pass (all-or-nothing before any writes) ---
        for u in updates:
            sname = u.get("sample_name", "").strip()
            field = u.get("field", "").strip()
            new_value = u.get("new_value", "").strip()

            if not sname:
                raise UpdateError("Update entry has an empty sample_name.")
            if sname not in existing_samples:
                raise UpdateError(f"Sample '{sname}' not found in database.")
            if field not in _VALID_FIELDS:
                raise UpdateError(
                    f"Invalid field '{field}' for sample '{sname}'. "
                    f"Allowed fields: {', '.join(sorted(_VALID_FIELDS))}."
                )
            if field == "sex" and new_value not in _VALID_SEX:
                raise UpdateError(
                    f"Invalid sex value '{new_value}' for sample '{sname}'. "
                    f"Must be 'male' or 'female'."
                )
            if field == "phenotype_codes":
                codes = [c.strip() for c in new_value.split(",") if c.strip()]
                if not codes:
                    raise UpdateError(
                        f"phenotype_codes for sample '{sname}' is empty after "
                        f"parsing '{new_value}'. Provide at least one non-empty code."
                    )

        # --- Apply changes ---
        event_time = datetime.now(timezone.utc).isoformat()
        changelog_entries: list[dict] = []

        for u in updates:
            sname = u["sample_name"].strip()
            field = u["field"].strip()
            new_value = u["new_value"].strip()
            sample_id = existing_samples[sname]

            if field == "sex":
                old_value: str = con.execute(
                    "SELECT sex FROM samples WHERE sample_id = ?", (sample_id,)
                ).fetchone()[0]
                con.execute(
                    "UPDATE samples SET sex = ? WHERE sample_id = ?",
                    (new_value, sample_id),
                )
                entry: dict = {
                    "sample": sname,
                    "field": "sex",
                    "old": old_value,
                    "new": new_value,
                }

            else:  # phenotype_codes
                codes = [c.strip() for c in new_value.split(",") if c.strip()]
                old_codes = sorted(
                    r[0]
                    for r in con.execute(
                        "SELECT phenotype_code FROM sample_phenotype WHERE sample_id = ?",
                        (sample_id,),
                    ).fetchall()
                )
                con.execute(
                    "DELETE FROM sample_phenotype WHERE sample_id = ?", (sample_id,)
                )
                con.executemany(
                    "INSERT INTO sample_phenotype (sample_id, phenotype_code) VALUES (?, ?)",
                    [(sample_id, code) for code in codes],
                )
                entry = {
                    "sample": sname,
                    "field": "phenotype_codes",
                    "old": ",".join(old_codes),
                    "new": ",".join(sorted(codes)),
                }

            if operator_note:
                entry["operator_note"] = operator_note

            con.execute(
                "INSERT INTO changelog (event_type, event_time, sample_names, notes)"
                " VALUES (?, ?, ?, ?)",
                (
                    "UPDATE_SAMPLE",
                    event_time,
                    json.dumps([sname]),
                    json.dumps(entry),
                ),
            )
            changelog_entries.append(entry)

        _regenerate_precomputed_bitmaps(con)

        # The commit applies every change at once. A failure between the two only
        # leaves a version label increased for nothing.
        current_version = manifest.get("db_version", "1.0")
        _update_manifest(
            db_dir,
            manifest["sample_count"],
            db_version=_bump_version(current_version),
        )
        con.commit()

    logger.info(
        "[update-metadata] Done. %d field change(s) applied.", len(changelog_entries)
    )
    return changelog_entries


def add_samples(
    db_dir: str,
    manifest_path: str,
    threads: int | None = None,
    tmp_dir: str | None = None,
    bed_dir: str | None = None,
    genome_build: str | None = None,
    db_version: str | None = None,
) -> dict:
    """Add new samples to the database without full rebuild.

    A technology already in the database keeps its capture regions; a BED with other
    regions only causes a warning. The new samples may have any ``padding_bp``, and
    those already stored keep theirs.
    """
    # Resolve threads: None → all available CPU cores
    effective_threads = max(1, os.cpu_count() or 1) if threads is None else max(1, threads)

    # Nothing below changes the database until staged.commit()
    with staged_update(db_dir) as staged:
        con = staged.con
        total_new = 0
        total_updated = 0

        # 1. Read DB manifest
        manifest = _read_manifest(db_dir)
        db_genome_build = manifest["genome_build"]

        # 2. Validate genome build if provided
        if genome_build is not None and genome_build != db_genome_build:
            raise UpdateError(
                f"genome_build mismatch: DB has '{db_genome_build}', got '{genome_build}'"
            )

        # 3. Refuse a database that already stores a chromosome in both layouts.
        # Checked before ingest so an operator is not told this after hours of work.
        mixed = storage.mixed_layout_chroms(os.path.join(db_dir, "variants"))
        if mixed:
            raise UpdateError(
                "Mixed variant layout: chromosome(s) "
                + ", ".join(mixed)
                + " have both variants/<chrom>/ (bucketed) and variants/<chrom>.parquet. "
                "The flat files were written by an older update-db and are invisible to "
                "queries; adding more samples would compound the error. Run "
                "'afquery check --db <db>' and follow the recovery procedure in the "
                "troubleshooting guide before retrying."
            )

        # 4. Parse new manifest
        samples_raw, techs_raw = parse_manifest(manifest_path, bed_dir)

        logger.info("[add-samples] Adding %d new sample(s)...", len(samples_raw))

        # 6. Check for duplicate sample names
        existing_names = {
            r[0] for r in con.execute("SELECT sample_name FROM samples").fetchall()
        }
        new_names = [s.sample_name for s in samples_raw]
        duplicates = [n for n in new_names if n in existing_names]
        if duplicates:
            raise UpdateError(
                f"Sample(s) already in database: {', '.join(duplicates)}"
            )

        # 7. Assign IDs sequentially from next available.
        # Use manifest's next_sample_id when present (survives removals) so IDs
        # are never reused even after a sample has been deleted.
        manifest_next = manifest.get("next_sample_id")
        db_next = _get_next_sample_id(con)
        starting_id = max(manifest_next if manifest_next is not None else 0, db_next)
        _refuse_unregistered_calls(db_dir, starting_id, effective_threads)
        new_samples = [
            Sample(
                sample_id=starting_id + i,
                sample_name=ps.sample_name,
                sex=ps.sex,
                tech_id=-1,  # filled below
                padding_bp=ps.padding_bp,
            )
            for i, ps in enumerate(samples_raw)
        ]

        # 8. Handle technologies
        capture_dir = os.path.join(db_dir, "capture")

        existing_techs = {
            r[1]: (r[0], r[2])
            for r in con.execute(
                "SELECT tech_id, tech_name, bed_path FROM technologies"
            ).fetchall()
        }

        tech_name_to_id: dict[str, int] = {}
        next_tech_id = _get_next_tech_id(con)

        for pt in techs_raw:
            if pt.tech_name in existing_techs:
                tech_id = existing_techs[pt.tech_name][0]
                tech_name_to_id[pt.tech_name] = tech_id
                if pt.bed_path is not None:
                    _warn_if_bed_differs(
                        pt.bed_path, pt.tech_name,
                        os.path.join(capture_dir, f"tech_{tech_id}.pickle"),
                    )
            else:
                tech_id = next_tech_id
                next_tech_id += 1
                con.execute(
                    "INSERT INTO technologies VALUES (?, ?, ?)",
                    (tech_id, pt.tech_name, pt.bed_path),
                )
                tech = Technology(
                    tech_id=tech_id, tech_name=pt.tech_name, bed_path=pt.bed_path
                )
                index_path = staged.path(f"capture/tech_{tech_id}.pickle")
                build_capture_indices([tech], str(index_path.parent))
                tech_name_to_id[pt.tech_name] = tech_id

        # Assign tech_ids to new samples
        for i, ps in enumerate(samples_raw):
            new_samples[i].tech_id = tech_name_to_id[ps.tech_name]

        # Before ingest, so an unreadable index is not found after hours of work
        for tech_id in sorted({s.tech_id for s in new_samples if s.padding_bp > 0}):
            name = f"capture/tech_{tech_id}.pickle"
            new_path = str(staged.path(name))
            path = new_path if os.path.exists(new_path) else os.path.join(db_dir, name)
            try:
                index = CaptureIndex.load(path)
            except Exception as exc:
                raise UpdateError(f"Cannot read capture index {path}: {exc}") from exc
            index.save_for_padded_samples(new_path)

        vcf_paths = [ps.vcf_path for ps in samples_raw]

        # 9. Ingest VCFs into a fresh directory, also inside a given tmp_dir: every
        # sample file in it is merged, so those of another run must not be there
        try:
            if tmp_dir is not None:
                os.makedirs(tmp_dir, exist_ok=True)
            work_dir = tempfile.mkdtemp(prefix="afquery_update_", dir=tmp_dir)
        except OSError as exc:
            raise UpdateError(
                f"Cannot use {tmp_dir or tempfile.gettempdir()} for temporary files: "
                f"{exc.strerror}"
            ) from exc

        try:
            ingest_all(new_samples, vcf_paths, work_dir, db_genome_build,
                       n_workers=effective_threads)

            # 10. Collect chroms from new temp files
            chroms = get_chroms_in_temp_files(work_dir, effective_threads)

            # Phase 2: build WES tech bitmaps from CURRENT DB state (existing + new samples)
            # so that filtered_bitmap recomputation uses the merged cohort.
            coverage_filter = manifest.get("coverage_filter", {})
            wes_tech_bitmaps: dict[int, BitMap] = {}
            new_wes_sample = False
            if coverage_filter and coverage_filter.get("min_covered", 0) > 0:
                rows = con.execute(
                    "SELECT s.sample_id, s.tech_id, t.bed_path FROM samples s"
                    " JOIN technologies t ON s.tech_id = t.tech_id"
                    " WHERE t.bed_path IS NOT NULL"
                ).fetchall()
                for sid, tid, _ in rows:
                    wes_tech_bitmaps.setdefault(tid, BitMap()).add(sid)
                # Include new samples (not yet inserted into samples table)
                for s in new_samples:
                    tech_obj = next(
                        (t for t in techs_raw if t.tech_name in tech_name_to_id
                         and tech_name_to_id[t.tech_name] == s.tech_id),
                        None,
                    )
                    if tech_obj is not None and tech_obj.bed_path is not None:
                        new_wes_sample = True
                        wes_tech_bitmaps.setdefault(s.tech_id, BitMap()).add(s.sample_id)

            # 11. Merge Parquet files. The layout is decided once for the whole
            # update so every chromosome in this batch agrees, including any
            # chromosome new to the database.
            variants_dir = os.path.join(db_dir, "variants")
            if wes_tech_bitmaps and new_wes_sample:
                # A WES tech just grew, and filtered_bitmap is derived from the
                # tech bitmaps at every row of every chromosome. Restricting the
                # recomputation to the chromosomes in this batch would leave the
                # added samples counted as homozygous reference everywhere else
                # their capture BED reaches. No tech grows for a WGS-only batch,
                # so nothing off the touched chromosomes can move and the whole
                # store does not need reading.
                chroms = sorted(set(chroms) | storage.stored_chroms(variants_dir))
            layout = storage.detect_layout(variants_dir)
            for chrom in chroms:
                n, u = _merge_chromosome_parquet(
                    chrom, db_dir, work_dir, staged,
                    coverage_filter=coverage_filter,
                    wes_tech_bitmaps=wes_tech_bitmaps or None,
                    layout=layout,
                    threads=effective_threads,
                )
                total_new += n
                total_updated += u
                logger.debug("  [add-samples] Merged %s: %d new, %d updated", chrom, n, u)
        finally:
            shutil.rmtree(work_dir, ignore_errors=True)

        # 12. Insert new samples and Phenotype pairs into SQLite
        ingested_at = datetime.now(timezone.utc).isoformat()
        con.executemany(
            "INSERT INTO samples (sample_id, sample_name, sex, tech_id, vcf_path, ingested_at)"
            " VALUES (?, ?, ?, ?, ?, ?)",
            [(s.sample_id, s.sample_name, s.sex, s.tech_id, vcf_paths[i], ingested_at)
             for i, s in enumerate(new_samples)],
        )
        store_sample_padding(con, new_samples)
        sample_phenotype_pairs = [
            (starting_id + i, code)
            for i, ps in enumerate(samples_raw)
            for code in ps.phenotype_codes
        ]
        con.executemany("INSERT INTO sample_phenotype VALUES (?, ?)", sample_phenotype_pairs)

        # 13. Regenerate precomputed bitmaps
        _regenerate_precomputed_bitmaps(con)

        # 14. Append changelog entry
        import json as _json
        sample_names_json = _json.dumps([s.sample_name for s in new_samples])
        con.execute(
            "INSERT INTO changelog (event_type, event_time, sample_names, notes) VALUES (?, ?, ?, ?)",
            ("add_samples", ingested_at, sample_names_json, f"{len(new_samples)} samples added"),
        )
        # sample_count is the number of samples the database holds, which is not
        # the next free id once anything has been removed.
        sample_count = con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]

        # 15. Update manifest (persist next_sample_id so future adds don't reuse IDs)
        next_id = starting_id + len(new_samples)
        # Resolve db_version: explicit value overrides auto-bump
        current_version = manifest.get("db_version", "1.0")
        new_version = db_version if db_version is not None else _bump_version(current_version)
        _update_manifest(db_dir, sample_count, next_sample_id=next_id, db_version=new_version,
                         out_path=staged.path("manifest.json"))
        staged.commit()

    logger.info("[add-samples] Done. %d sample(s) added.", len(new_samples))

    return {
        "new_samples": len(new_samples),
        "new_variants": total_new,
        "updated_variants": total_updated,
    }


def remove_samples(db_dir: str, sample_names: list[str]) -> dict:
    """Remove samples from the database by clearing their bitmap bits."""
    if not sample_names:
        return {"removed": [], "not_found": []}

    # Nothing below changes the database until staged.commit()
    with staged_update(db_dir) as staged:
        con = staged.con
        manifest = _read_manifest(db_dir)

        # 1. Look up sample IDs for given names
        placeholders = ",".join("?" * len(sample_names))
        rows = con.execute(
            f"SELECT sample_id, sample_name FROM samples WHERE sample_name IN ({placeholders})",
            sample_names,
        ).fetchall()

        found_names = {r[1] for r in rows}
        missing = [n for n in sample_names if n not in found_names]
        if missing:
            raise UpdateError(f"Sample(s) not found: {', '.join(missing)}")

        logger.info("[remove-samples] Removing %d sample(s)...", len(found_names))

        removal_ids = BitMap([r[0] for r in rows])
        id_list = list(removal_ids)

        # 2-3. Clear bits from every Parquet file, in either layout
        variants_dir = os.path.join(db_dir, "variants")
        for pq_file in storage.iter_variant_parquets(variants_dir):
            _clear_bits_from_parquet(str(pq_file), removal_ids, staged)
            logger.debug("  [remove-samples] %s cleared", pq_file.name)

        # 4-5. Delete from SQLite
        ph2 = ",".join("?" * len(id_list))
        con.execute(f"DELETE FROM sample_phenotype WHERE sample_id IN ({ph2})", id_list)
        con.execute(f"DELETE FROM samples WHERE sample_id IN ({ph2})", id_list)

        # 6. Regenerate precomputed bitmaps
        _regenerate_precomputed_bitmaps(con)

        # Append changelog entry
        import json as _json
        removed_names_json = _json.dumps(list(found_names))
        event_time = datetime.now(timezone.utc).isoformat()
        con.execute(
            "INSERT INTO changelog (event_type, event_time, sample_names, notes) VALUES (?, ?, ?, ?)",
            ("remove_samples", event_time, removed_names_json, f"{len(found_names)} samples removed"),
        )

        # 7. Get new count and preserve next_sample_id for future adds
        new_count = con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]
        max_id_row = con.execute("SELECT MAX(sample_id) FROM samples").fetchone()
        max_id = max_id_row[0] if max_id_row[0] is not None else -1
        # next_sample_id should always be at least max_id + 1 (from manifest or DB)
        next_id = max(manifest.get("next_sample_id", max_id + 1), max_id + 1)

        # 8. Update manifest (preserve next_sample_id to prevent reuse after removal)
        _update_manifest(db_dir, new_count, next_sample_id=next_id,
                         out_path=staged.path("manifest.json"))
        staged.commit()

    logger.info("[remove-samples] Done.")

    return {"removed": list(sample_names), "not_found": []}


def check_database(db_dir: str) -> list[CheckResult]:
    """Validate database integrity. Returns list of CheckResult."""
    results: list[CheckResult] = []

    def err(msg: str) -> None:
        results.append(CheckResult("error", msg))

    def warn(msg: str) -> None:
        results.append(CheckResult("warning", msg))

    def info(msg: str) -> None:
        results.append(CheckResult("info", msg))

    # Check 0: no update is half applied (manifest.json is missing meanwhile)
    try:
        storage.check_readable(db_dir)
    except storage.InterruptedUpdateError as e:
        err(str(e))
        return results
    if os.path.exists(os.path.join(db_dir, storage.STAGING_DIR)):
        warn(
            f"{storage.STAGING_DIR} belongs to an update that is running or was "
            "interrupted before changing anything. The database is not affected, and the "
            "next update-db deletes it."
        )

    # Check 1: manifest.json exists
    manifest_path = os.path.join(db_dir, "manifest.json")
    if not os.path.exists(manifest_path):
        err("manifest.json not found")
        return results

    # Check 2: manifest.json parses as JSON
    try:
        with open(manifest_path) as f:
            manifest = json.load(f)
    except (json.JSONDecodeError, OSError) as e:
        err(f"manifest.json parse error: {e}")
        return results

    # Check 3: required keys present
    required_keys = {"genome_build", "sample_count"}
    missing_keys = required_keys - set(manifest.keys())
    if missing_keys:
        err(f"manifest.json missing keys: {', '.join(sorted(missing_keys))}")
        return results

    # Check 4: genome_build is valid
    if manifest["genome_build"] not in VALID_GENOME_BUILDS:
        err(f"Invalid genome_build: '{manifest['genome_build']}'")

    # Check 5: metadata.sqlite exists
    sqlite_path = os.path.join(db_dir, "metadata.sqlite")
    if not os.path.exists(sqlite_path):
        err("metadata.sqlite not found")
        return results

    # Check 6: all 4 tables exist in SQLite
    required_tables = {"samples", "technologies", "sample_phenotype", "precomputed_bitmaps"}
    try:
        con = sqlite3.connect(sqlite_path)
        existing_tables = {
            r[0]
            for r in con.execute(
                "SELECT name FROM sqlite_master WHERE type='table'"
            ).fetchall()
        }
        missing_tables = required_tables - existing_tables
        if missing_tables:
            err(f"SQLite missing tables: {', '.join(sorted(missing_tables))}")
            con.close()
            return results
    except Exception as e:
        err(f"SQLite open error: {e}")
        return results

    n_techs = 0
    n_padded = 0
    registered_names: dict[int, str] = {}

    try:
        # Check 7: sample_count matches COUNT(*) FROM samples
        db_count = con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]
        if manifest["sample_count"] != db_count:
            warn(
                f"sample_count mismatch: manifest says {manifest['sample_count']}, "
                f"database has {db_count}"
            )

        # Check 8: capture pickle files exist for each tech_id
        tech_ids = [
            r[0] for r in con.execute("SELECT tech_id FROM technologies").fetchall()
        ]
        n_techs = len(tech_ids)
        n_padded = len(load_sample_padding(con))
        capture_dir = os.path.join(db_dir, "capture")
        for tech_id in tech_ids:
            pickle_path = os.path.join(capture_dir, f"tech_{tech_id}.pickle")
            if not os.path.exists(pickle_path):
                err(f"Missing capture index: tech_{tech_id}.pickle")

        registered_names = dict(con.execute("SELECT sample_id, sample_name FROM samples"))

    finally:
        con.close()

    registered = BitMap(registered_names)
    next_sample_id = max(manifest.get("next_sample_id") or 0, max(registered_names, default=-1) + 1)
    stored, carriers = BitMap(), BitMap()    # sample_ids in any bitmap, and in those of calls

    # Check 9: variants/ directory exists
    variants_dir = os.path.join(db_dir, "variants")
    if not os.path.exists(variants_dir):
        err("variants/ directory not found")
        return results

    # Check 9b: no chromosome is stored in both layouts at once
    for chrom in storage.mixed_layout_chroms(variants_dir):
        err(
            f"{chrom}: both variants/{chrom}/ (bucketed) and variants/{chrom}.parquet "
            f"exist. Queries read only the bucketed files, so every sample whose calls "
            f"live in {chrom}.parquet is silently counted as homozygous reference and "
            f"biases allele frequencies downward. See the troubleshooting guide: "
            f"'Samples Added by update-db Are Missing From Queries'."
        )

    parquet_files = [str(p) for p in storage.iter_variant_parquets(variants_dir)]
    n_chroms = len(storage.flat_chroms(variants_dir)) + len(
        storage.partitioned_chroms(variants_dir)
    )

    expected_fields = {
        "pos":        pa.uint32(),
        "ref":        pa.large_utf8(),
        "alt":        pa.large_utf8(),
        "het_bitmap": pa.large_binary(),
        "hom_bitmap": pa.large_binary(),
    }

    for pq_path in parquet_files:
        basename = os.path.basename(pq_path)
        if basename.startswith("bucket_"):
            chrom = os.path.basename(os.path.dirname(pq_path))
            label = f"{chrom}/{basename}"
        else:
            chrom = basename.replace(".parquet", "")
            label = f"{chrom}.parquet"

        # Check 10: each Parquet file readable
        try:
            table = pq.read_table(pq_path)
        except Exception as e:
            err(f"{label}: read error: {e}")
            continue

        # Check 11: correct schema
        for fname, ftype in expected_fields.items():
            if fname not in table.schema.names:
                err(f"{label}: missing field '{fname}'")
            elif table.schema.field(fname).type != ftype:
                err(
                    f"{label}: field '{fname}' has wrong type "
                    f"'{table.schema.field(fname).type}' (expected '{ftype}')"
                )

        # Check 12: rows sorted by (pos, alt)
        if len(table) > 1:
            pos_col = table["pos"].to_pylist()
            alt_col = table["alt"].to_pylist()
            pairs = list(zip(pos_col, alt_col))
            if pairs != sorted(pairs):
                warn(f"{label}: rows not sorted by (pos, alt)")

        # Check 13: every bit belongs to a registered sample, and vice versa
        for name in table.schema.names:
            if name.endswith("_bitmap"):
                ids = _bitmap_ids(table[name])
                stored |= ids
                if name != "filtered_bitmap":
                    carriers |= ids

    unregistered = stored - registered
    if unregistered:
        # Queries ignore them, but an older release gives the next ids to new samples
        severity = err if unregistered.max() >= next_sample_id else warn
        severity(
            f"The Parquet files hold calls of {len(unregistered)} sample(s) that are not in "
            "the database, left by an interrupted update of an older release or by a "
            "removal. Queries ignore them, but do not add samples with afquery 0.8.0 or "
            "earlier, which would inherit them. Remove them with 'afquery update-db --db "
            f"{db_dir} --compact'."
        )
    silent = registered - carriers
    if silent and parquet_files:
        names = [registered_names[i] for i in list(silent)[:5]]
        warn(
            f"{len(silent)} sample(s) have no calls at all: {', '.join(names)}"
            f"{', ...' if len(silent) > 5 else ''}. They count as homozygous reference "
            "wherever they are covered. Unless their VCFs are empty, an interrupted update "
            "of an older release lost their calls: remove the samples and add them again."
        )

    # Check 14: info summary
    info(
        f"genome_build={manifest['genome_build']}, "
        f"sample_count={manifest['sample_count']}, "
        f"chroms={n_chroms}, "
        f"techs={n_techs}"
    )
    if n_padded:
        info(f"{n_padded} sample(s) with padded capture regions (padding_bp > 0)")

    return results
