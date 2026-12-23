import bisect
import itertools
import os
import pickle
import sqlite3
from typing import TYPE_CHECKING

from .constants import ALL_CHROMS, normalize_chrom
from .models import Technology

if TYPE_CHECKING:
    import pyranges as pr


def _is_bed_header(line: str) -> bool:
    fields = line.split(maxsplit=1)
    return not fields or fields[0].startswith("#") or fields[0] in ("browser", "track")


class BedError(ValueError):
    """A BED file whose regions cannot be read."""


def _bed_position(text: str) -> "int | None":
    """Coordinate written in `text`, or None. Whole numbers such as 100.0 or 1e3 count."""
    try:
        value = float(text)
        return int(value) if value.is_integer() else None
    except ValueError:
        return None


def _is_column_names(line: str) -> bool:
    """True for a line like ``chrom start end``, unlike a region with bad coordinates."""
    names = line.split()
    return (
        len(names) >= 3
        and _bed_position(names[1]) is None
        and _bed_position(names[2]) is None
        and normalize_chrom(names[0]) not in ALL_CHROMS
    )


def _read_bed_regions(bed_path: str) -> list[tuple[str, int, int]]:
    """Regions of a BED file as (chrom, start, end). Raises BedError on a bad line.

    A file with only comments and ``browser`` and ``track`` lines has no regions, but
    one with other content and no region is not a BED.
    """
    with open(bed_path, "rb") as fh:
        head = fh.read(65536)
    if head.startswith(b"\x1f\x8b"):
        raise BedError(f"{bed_path} is compressed with gzip: decompress it first")
    if b"\0" in head:
        raise BedError(f"{bed_path} is not a text file")
    regions = []
    first = True
    with open(bed_path, encoding="utf-8-sig", errors="replace") as fh:
        for number, line in enumerate(fh, 1):
            if _is_bed_header(line):
                continue
            if first:
                first = False
                if _is_column_names(line):
                    continue
            # Quotes have no meaning in a BED, so the line is split as it is
            chrom, *coords = line.rstrip("\n").split("\t")[:3]
            start, end = map(_bed_position, coords) if len(coords) == 2 else (None, None)
            if not chrom.strip() or start is None or end is None:
                raise BedError(
                    f"{bed_path}, line {number}: expected chrom, start and end separated by "
                    f"tabs, found {line.rstrip()[:80]!r}"
                )
            regions.append((chrom, start, end))
    if not regions and not first:
        raise BedError(f"{bed_path} has text but no regions")
    return regions


class CaptureIndex:
    """Interval index over a capture BED, queried by 1-based position.

    Chromosome keys in ``_index`` are always normalized (see
    :func:`~afquery.constants.normalize_chrom`), because queries reach
    :meth:`covers` already normalized. BED files in the wild use either
    convention ('1' for GRCh37/hs37d5, 'chr1' for hg38), so normalizing on
    construction is what keeps the two sides in agreement.
    """

    _always_covered: bool
    _pr: "pr.PyRanges | None"
    # Per-chrom sorted interval index, keyed by normalized chrom:
    #   {chrom: (sorted_starts, corresponding_ends, running_max_of_ends)}
    # The running max lets covers() answer in O(log n) — see there.
    _index: "dict[str, tuple[list[int], list[int], list[int]]]"

    def __init__(self, *, always_covered: bool = False, pyranges_obj=None):
        self._always_covered = always_covered
        self._pr = pyranges_obj
        self._index = {}
        if pyranges_obj is not None:
            df = pyranges_obj.df
            by_chrom: dict[str, list[tuple[int, int]]] = {}
            for chrom, group in df.groupby("Chromosome", observed=True):
                # Normalizing can merge two groups ('1' and 'chr1') into one key,
                # so accumulate before sorting rather than assigning per group.
                key = normalize_chrom(str(chrom))
                by_chrom.setdefault(key, []).extend(
                    zip(group["Start"].tolist(), group["End"].tolist())
                )
            self._index = {
                chrom: self._pack(pairs) for chrom, pairs in by_chrom.items()
            }

    @staticmethod
    def _pack(pairs: list[tuple[int, int]]) -> tuple[list[int], list[int], list[int]]:
        """Sort (start, end) pairs by start and precompute the running max of ends."""
        pairs = sorted(pairs)
        starts = [s for s, _ in pairs]
        ends = [e for _, e in pairs]
        return starts, ends, list(itertools.accumulate(ends, max))

    @classmethod
    def wgs(cls) -> "CaptureIndex":
        return cls(always_covered=True)

    @classmethod
    def from_bed(cls, bed_path: str) -> "CaptureIndex":
        """Index the regions of a BED file, empty if it has none.

        Comments, ``browser`` and ``track`` lines and blank lines are ignored wherever
        they are, and so is a line of column names before the first region. Any other
        line that is not a region raises BedError.
        """
        regions = _read_bed_regions(bed_path)
        if not regions:
            return cls()  # the caller reports it (see describe_capture_problem)

        # Slow to import and only needed to read a BED, never to query a database
        import pandas as pd
        import pyranges as pr

        df = pd.DataFrame(regions, columns=["Chromosome", "Start", "End"])
        return cls(pyranges_obj=pr.PyRanges(df))

    def covers(self, chrom: str, pos: int, padding_bp: int = 0) -> bool:
        """Return True if 1-based pos is within any region for this chrom.

        BED is 0-based half-open: [Start, End) → 1-based: Start < pos <= End

        ``padding_bp`` extends every region by that many bases on each side, clipped
        at the start of the chromosome: Start < pos + padding and End >= pos - padding.
        """
        if self._always_covered:
            return True
        entry = self._index.get(chrom)
        # Padding must not reach below position 1
        if entry is None or pos < 1:
            return False
        starts, _ends, max_ends = entry
        # Find rightmost interval whose Start < pos (0-based start, so Start < pos_1based)
        # bisect_left gives insertion point for pos in starts; all starts[:idx] < pos.
        # Padding shifts every Start equally, so shifting pos instead gives the same prefix.
        idx = bisect.bisect_left(starts, pos + padding_bp) - 1
        # Intervals may overlap, so any of starts[:idx+1] could reach pos. max_ends[idx]
        # is the largest End among them, so it alone decides — no backwards scan needed.
        return idx >= 0 and max_ends[idx] >= pos - padding_bp

    @property
    def is_always_covered(self) -> bool:
        """True for the WGS sentinel: every position counts as covered."""
        return self._always_covered

    def indexed_chroms(self) -> set[str]:
        """Normalized chrom names present in the index, unknown contigs included."""
        return set(self._index)

    def known_chroms(self) -> set[str]:
        """Indexed chrom names that are real chromosomes (subset of ALL_CHROMS)."""
        return self.indexed_chroms() & set(ALL_CHROMS)

    def is_empty(self) -> bool:
        """True when the index holds no intervals at all.

        The WGS sentinel is not empty — it covers everything without an index.
        """
        return not self._always_covered and not self._index

    def _merged(self) -> dict[str, list[tuple[int, int]]]:
        """Disjoint intervals per chrom, touching ones joined.

        An isolated empty interval is kept: it covers nothing by itself, but it does
        once padded.
        """
        merged: dict[str, list[tuple[int, int]]] = {}
        for chrom, (starts, ends, _max_ends) in self._index.items():
            out: list[tuple[int, int]] = []
            for start, end in zip(starts, ends):
                if out and start <= out[-1][1]:
                    out[-1] = (out[-1][0], max(out[-1][1], end))
                else:
                    out.append((start, end))
            merged[chrom] = out
        return merged

    def same_regions(self, other: "CaptureIndex") -> bool:
        """True if both indices cover the same positions whatever the padding.

        Row order, duplicates and how a region is split into intervals do not matter.
        """
        if self._always_covered or other._always_covered:
            return self._always_covered == other._always_covered
        return self._merged() == other._merged()

    def __getstate__(self) -> dict:
        """Pickle without _pr — nothing outside this class reads the PyRanges object.

        Keeping it put a pandas DataFrame in every WES pickle and made loading depend
        on the pyranges/pandas versions that wrote it. Worse, __init__ normalizes the
        chrom keys of _index but not of _pr, so a pickled _pr is a stale copy of the
        raw BED names — exactly what a future reader would reintroduce this bug from.
        _index alone answers covers() and is enough to rebuild after a normalization
        change.
        """
        state = self.__dict__.copy()
        state.pop("_pr", None)
        return state

    def __setstate__(self, state: dict) -> None:
        """Migrate pickles written by older versions.

        Three generations are repaired here, so existing databases self-heal on
        load with no rebuild:
          1. no _index at all (pre binary-search refactor) — rebuilt from _pr;
          2. un-normalized chrom keys ('1' instead of 'chr1'), which made covers()
             miss every WES technology and silently drop them from AN;
          3. 2-tuple entries lacking the running max of ends.
        """
        self.__dict__.update(state)
        # Pickles written since __getstate__ carry no _pr; keep the attribute present
        # so it stays safe to read on any restored object.
        self.__dict__.setdefault("_pr", None)
        index = getattr(self, "_index", None)

        if index is None:
            self._index = {}
            if getattr(self, "_pr", None) is not None:
                CaptureIndex.__init__(
                    self,
                    always_covered=self._always_covered,
                    pyranges_obj=self._pr,
                )
            return

        needs_migration = any(
            chrom != normalize_chrom(chrom) or len(entry) < 3
            for chrom, entry in index.items()
        )
        if not needs_migration:
            return

        # Rebuild from the stored intervals rather than from _pr: _pr is absent in
        # some pickles, and the intervals themselves are all we need.
        by_chrom: dict[str, list[tuple[int, int]]] = {}
        for chrom, entry in index.items():
            starts, ends = entry[0], entry[1]
            by_chrom.setdefault(normalize_chrom(chrom), []).extend(zip(starts, ends))
        self._index = {chrom: self._pack(pairs) for chrom, pairs in by_chrom.items()}

    def save(self, path: str) -> None:
        with open(path, "wb") as f:
            pickle.dump(self, f)

    def save_for_padded_samples(self, path: str) -> None:
        """Atomically save this index so that only releases with sample padding load it."""
        marked = SamplePaddedCaptureIndex()
        marked.__dict__.update(self.__dict__)
        tmp_path = f"{path}.tmp"
        marked.save(tmp_path)
        os.replace(tmp_path, path)

    @classmethod
    def load(cls, path: str) -> "CaptureIndex":
        with open(path, "rb") as f:
            return pickle.load(f)


class SamplePaddedCaptureIndex(CaptureIndex):
    """Index of a technology with padded samples; behaves exactly like its base class.

    Only the name matters. Releases that predate sample padding would ignore it and
    report a wrong AN without notice. They cannot resolve this class when unpickling,
    so opening such a database with them fails instead.
    """


def has_sample_padding(con: sqlite3.Connection) -> bool:
    """True if the samples table has the padding_bp column.

    It is created with the first padded sample, so most databases lack it.
    """
    return any(r[1] == "padding_bp" for r in con.execute("PRAGMA table_info(samples)"))


def load_sample_padding(con: sqlite3.Connection) -> dict[int, int]:
    """Padding by sample_id, for the samples whose padding is not 0."""
    if not has_sample_padding(con):
        return {}
    return dict(con.execute("SELECT sample_id, padding_bp FROM samples WHERE padding_bp > 0"))


def describe_capture_problem(index: CaptureIndex, tech_name: str) -> "str | None":
    """Return a ready-to-emit message if this index cannot cover anything, else None.

    Build time and load time both need this verdict; sharing one implementation is
    what stops them drifting on what counts as broken. The two failures are reported
    separately because they need different fixes:
      - empty: the BED held no intervals (missing, empty or malformed file);
      - unknown contigs: intervals exist but none is on a real chromosome.
    """
    if index.is_always_covered or index.known_chroms():
        return None
    consequence = (
        "its samples will be counted as uncovered at every position, "
        "lowering AN and inflating AF."
    )
    if index.is_empty():
        return f"Capture regions for technology {tech_name!r} are empty — {consequence}"
    found = sorted(index.indexed_chroms())
    shown = ", ".join(found[:5]) + (", ..." if len(found) > 5 else "")
    return (
        f"Capture regions for technology {tech_name!r} match no known chromosome "
        f"(found: {shown}) — {consequence}"
    )


def load_capture_indices(
    technologies: list[Technology], capture_dir: str
) -> dict[int, "CaptureIndex"]:
    result = {}
    for tech in technologies:
        path = f"{capture_dir}/tech_{tech.tech_id}.pickle"
        try:
            result[tech.tech_id] = CaptureIndex.load(path)
        except FileNotFoundError as exc:
            # Defaulting to WGS here would silently inflate AN, so this must stay fatal
            # — only the message improves.
            raise FileNotFoundError(
                f"Missing capture index for technology {tech.tech_name!r} at {path} — "
                "the database is incomplete; rebuild it or re-run 'afquery update-db'."
            ) from exc
    return result
