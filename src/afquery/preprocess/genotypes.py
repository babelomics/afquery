"""Genotypes of every variant, read from the ingested samples in parts that fit in memory.

Gathering the calls of a variant needs all of them in memory, and DuckDB cannot move
that aggregation to disk. The calls in 1 Mbp grow with the cohort without limit, so
above some number they are gathered for a few positions at a time.
"""
import os
import re
from contextlib import suppress
from typing import Iterator

import duckdb
import numpy as np

from .. import storage

# Calls gathered at once. Larger parts are not faster, and smaller ones read the
# copied calls more times.
MAX_PART_CALLS = 10_000_000
# Memory limit needed for each of them, with room for the rest of the process
BYTES_PER_CALL = 200

_UNITS = {"bytes": 1, "KiB": 2**10, "MiB": 2**20, "GiB": 2**30, "TiB": 2**40}


def check_memory_limit(value: str) -> None:
    """Raise ValueError if DuckDB does not accept a memory limit."""
    con = storage.connect()
    try:
        if value:
            con.execute(f"SET memory_limit='{value}'")
    except duckdb.Error as exc:
        raise ValueError(
            f"Invalid memory limit '{value}': use a number and a unit, such as 512MB or 2GB "
            f"({str(exc).splitlines()[0]})"
        ) from exc
    finally:
        con.close()


def _part_calls(con: duckdb.DuckDBPyConnection) -> int:
    """Calls that can be gathered at once within the memory limit of the connection."""
    # DuckDB writes any limit it accepts ('2GB', '1.5GiB') as, for example, '1.8 GiB'
    limit = con.execute("SELECT current_setting('memory_limit')").fetchone()[0]
    match = re.fullmatch(r"([\d.]+) (\w+)", limit)
    if match is None or match[2] not in _UNITS:
        return MAX_PART_CALLS
    limit_bytes = float(match[1]) * _UNITS[match[2]]
    return max(1, min(MAX_PART_CALLS, int(limit_bytes / BYTES_PER_CALL)))


def _split_positions(positions: np.ndarray, calls: np.ndarray, part_calls: int) -> list[tuple[int, int]]:
    """Consecutive [first, last] ranges of positions with up to `part_calls` calls each.

    A position is never divided, so one with more calls than that is a part of its own.
    """
    total = np.cumsum(calls)
    parts = []
    start = done = 0
    while start < len(positions):
        end = max(start + 1, int(np.searchsorted(total, done + part_calls, side="right")))
        parts.append((int(positions[start]), int(positions[end - 1])))
        start, done = end, int(total[end - 1])
    return parts


def iter_variants(
    source: str,
    where: str,
    params: list,
    work_dir: str,
    memory_limit: str | None = None,
    threads: int | None = 1,
    n_calls: int | None = None,
    quality: bool = True,
) -> Iterator[tuple]:
    """Yield each variant with the calls of its samples, sorted by (pos, alt).

    The rows are (pos, ref, alt, sample_ids, gt_acs, filter_passes), followed by
    (dps, gqs, quals) if `quality`. The lists are in no particular order, but the same
    in all of them.

    `source` is a path or glob, escaped for SQL, and `where` selects its rows.
    `n_calls` is the number selected, if known. `work_dir` is an existing directory for
    this call alone, which the caller removes.
    """
    columns = ["gt_ac", "filter_pass"] + (["dp", "gq", "qual"] if quality else [])
    # Not list(... ORDER BY sample_id): each list would be sorted on its own, which takes
    # up to 1,500 bytes per call before DuckDB 2 and most of the time in any version.
    # Without it, every list gets the calls of a variant in the order they are read.
    lists = ", ".join(f"list({c})" for c in ["sample_id", *columns])

    con = storage.connect(threads)

    def variants(source: str, where: str, params: list) -> Iterator[tuple]:
        con.execute(
            f"SELECT pos, ref, alt, {lists} "
            f"FROM read_parquet('{source}', hive_partitioning=false) {where} "
            "GROUP BY pos, ref, alt ORDER BY pos, alt", params,
        )
        # One at a time: as Python objects the calls take several times more memory
        while (row := con.fetchone()) is not None:
            yield row

    try:
        if memory_limit:
            con.execute(f"SET memory_limit='{memory_limit}'")
        con.execute("SET preserve_insertion_order=false")
        # DuckDB 1.3 to 1.5 fills the memory limit with the files it has read, which are
        # not read again. Earlier versions lack the setting.
        with suppress(duckdb.CatalogException):
            con.execute("SET enable_external_file_cache=false")
        con.execute("SET enable_progress_bar=false")
        # By default DuckDB writes what does not fit in memory to the current directory
        con.execute("SET temp_directory='{}'".format(os.path.join(work_dir, "duckdb").replace("'", "''")))

        part_calls = _part_calls(con)
        if n_calls is None:
            n_calls = con.execute(
                f"SELECT count(*) FROM read_parquet('{source}', hive_partitioning=false) {where}", params
            ).fetchone()[0]
        if n_calls <= part_calls:
            yield from variants(source, where, params)
            return

        # The source holds other calls too, and reading all of it for every part would
        # take longer than gathering them
        copy = os.path.join(work_dir, "calls.parquet").replace("'", "''")
        con.execute(
            f"COPY (SELECT pos, ref, alt, sample_id, {', '.join(columns)} "
            f"FROM read_parquet('{source}', hive_partitioning=false) {where}) "
            f"TO '{copy}' (FORMAT PARQUET)", params,
        )
        con.execute(
            f"SELECT pos, count(*) FROM read_parquet('{copy}', hive_partitioning=false) "
            "GROUP BY pos ORDER BY pos"
        )
        # Not fetchnumpy, which fails in old versions of DuckDB with numpy 2
        counts = []
        while chunk := con.fetchmany(100_000):
            counts.append(np.array(chunk, dtype=np.int64))
        positions, calls = np.concatenate(counts).T
        for first, last in _split_positions(positions, calls, part_calls):
            yield from variants(copy, f"WHERE pos BETWEEN {first} AND {last}", [])
    finally:
        con.close()
