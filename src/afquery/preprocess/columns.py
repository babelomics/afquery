"""Contents of a file of variants, gathered row by row without holding them in memory.

Parquet stores each column of a row group whole, so nothing can be written until the
last variant is known. A bitmap takes up to 8 KB per 65,536 samples, in particular the
filtered_bitmap when the samples of a kit are interleaved with others, and those of
1 Mbp may need several GB. Long columns are kept in temporary files instead.
"""
import contextlib
import io
import mmap
import os
import threading
from array import array
from collections.abc import Iterator

import pyarrow as pa
import pyarrow.parquet as pq

PARQUET_SCHEMA = pa.schema([
    ("pos",                 pa.uint32()),
    ("ref",                 pa.large_utf8()),
    ("alt",                 pa.large_utf8()),
    ("het_bitmap",          pa.large_binary()),
    ("hom_bitmap",          pa.large_binary()),
    ("fail_bitmap",         pa.large_binary()),
    ("filtered_bitmap",     pa.large_binary()),  # Phase 2: WES non-carriers w/ uncertain coverage
    ("quality_pass_bitmap", pa.large_binary()),  # Phase 2: carriers meeting DP/GQ/QUAL thresholds
])
KEYS, BITMAPS = PARQUET_SCHEMA.names[:3], PARQUET_SCHEMA.names[3:]

# A column of bitmaps goes to a file when it is longer than this
SPILL_BYTES = 16_000_000


class _BinaryColumn:
    def __init__(self, path: str):
        self._path = path
        self._data: io.BufferedIOBase = io.BytesIO()
        self._offsets = array("q", [0])

    def append(self, value: bytes) -> None:
        self._data.write(value)
        self._offsets.append(self._offsets[-1] + len(value))
        if self._offsets[-1] > SPILL_BYTES and isinstance(self._data, io.BytesIO):
            file = open(self._path, "w+b", buffering=1 << 20)
            file.write(self._data.getbuffer())
            self._data = file

    def to_arrow(self) -> tuple[pa.Array, mmap.mmap | None]:
        """The column without copying it, and the map of its file if it has one."""
        mapped = None
        if isinstance(self._data, io.BytesIO):
            data = pa.py_buffer(self._data.getbuffer())
        else:
            self._data.flush()
            mapped = mmap.mmap(self._data.fileno(), 0, access=mmap.ACCESS_READ)
            data = pa.py_buffer(mapped)
        buffers = [None, pa.py_buffer(self._offsets), data]
        return pa.LargeBinaryArray.from_buffers(pa.large_binary(), len(self._offsets) - 1, buffers), mapped

    def close(self) -> None:
        if not isinstance(self._data, io.BytesIO):
            self._data.close()
            os.remove(self._path)


@contextlib.contextmanager
def _releasing(maps: list[mmap.mmap]) -> Iterator[None]:
    """Let go of the pages already read of some mapped files, every little while.

    The system would only do it when it runs short of memory, and until then they
    count as memory of the process. A page released too early is just read again.
    """
    done = threading.Event()

    def release() -> None:
        while not done.wait(0.05):
            for m in maps:
                m.madvise(mmap.MADV_DONTNEED)

    thread = threading.Thread(target=release, daemon=True)
    if maps:
        thread.start()
    try:
        yield
    finally:
        done.set()
        if maps:
            thread.join()


class VariantColumns:
    """Rows of a new file of variants. Use as a context manager.

    ``work_dir`` is an existing directory for its temporary files.
    """

    def __init__(self, work_dir: str):
        self._keys: tuple[list, ...] = ([], [], [])
        self._bitmaps = [_BinaryColumn(os.path.join(work_dir, name)) for name in BITMAPS]

    def __enter__(self) -> "VariantColumns":
        return self

    def __exit__(self, *exc) -> None:
        for column in self._bitmaps:
            column.close()

    def __len__(self) -> int:
        return len(self._keys[0])

    def append(self, pos: int, ref: str, alt: str, bitmaps: list[bytes]) -> None:
        """Add a variant, with its serialized bitmaps in the order of the schema."""
        for column, value in zip(self._keys, (pos, ref, alt)):
            column.append(value)
        for column, value in zip(self._bitmaps, bitmaps, strict=True):
            column.append(value)

    def write(self, path: str | os.PathLike, row_group_size: int) -> None:
        keys = [pa.array(values, type=PARQUET_SCHEMA.field(name).type)
                for name, values in zip(KEYS, self._keys)]
        bitmaps, maps = zip(*(column.to_arrow() for column in self._bitmaps))
        table = pa.table([*keys, *bitmaps], schema=PARQUET_SCHEMA)
        with _releasing([m for m in maps if m is not None]):
            pq.write_table(table, path, row_group_size=row_group_size)
