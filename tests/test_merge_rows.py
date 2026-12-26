"""Adding calls to a file of variants changes only the rows of those calls."""
import pyarrow.parquet as pq
import pytest
from pyroaring import BitMap

from afquery.preprocess.build import _make_table
from afquery.preprocess.update import _merge_and_recompute_file, _merge_rows_into_file

NONE = BitMap()


class Staged:
    def __init__(self, path):
        self.path = path

    def path_for(self, _):
        return str(self.path)


def _write(path, rows, drop=()):
    columns = [[r[i] for r in rows] for i in range(3)]
    columns += [[BitMap(r[i]).serialize() for r in rows] for i in range(3, 8)]
    pq.write_table(_make_table(*columns).drop_columns(list(drop)), path)


def _read(path):
    return [
        (r["pos"], r["ref"], r["alt"], *(set(BitMap.deserialize(r[f"{name}_bitmap"]))
         for name in ("het", "hom", "fail", "filtered", "quality_pass")))
        for r in pq.read_table(path).to_pylist()
    ]


STORED = [
    (10, "A", "C", {1}, set(), {2}, {3}, {1}),
    (20, "AT", "A", {1}, set(), set(), set(), set()),
    (20, "A", "G", {2}, {3}, set(), set(), set()),
    (20, "AT", "G", {4}, set(), set(), set(), set()),
    (30, "C", "T", set(), {1}, set(), set(), set()),
]


def _merge(tmp_path, new_rows, stored=STORED, drop=(), min_covered=0, techs=None):
    path, out = tmp_path / "in.parquet", tmp_path / "out.parquet"
    if stored:
        _write(path, stored, drop)
    if min_covered:
        counts = _merge_and_recompute_file(
            str(path), new_rows, min_covered, techs, 100_000, Staged(out), str(tmp_path))
    else:
        counts = _merge_rows_into_file(str(path), new_rows, 100_000, Staged(out))
    return counts, _read(out) if out.exists() else None


def test_new_calls_new_variants_and_the_rest(tmp_path):
    new = [
        (5, "G", "A", BitMap([7]), NONE, NONE, NONE),
        (20, "A", "C", NONE, BitMap([7]), NONE, NONE),
        (20, "A", "G", NONE, BitMap([7]), BitMap([8]), NONE),
        (40, "G", "T", NONE, NONE, BitMap([7]), NONE),
    ]
    counts, rows = _merge(tmp_path, new)
    assert counts == (3, 1)
    empty = set()
    assert rows == [
        (5, "G", "A", {7}, empty, empty, empty, empty),
        STORED[0],
        STORED[1],
        (20, "A", "C", empty, {7}, empty, empty, empty),
        (20, "A", "G", {2}, {3, 7}, {8}, empty, empty),
        STORED[3],
        STORED[4],
        (40, "G", "T", empty, empty, {7}, empty, empty),
    ]


def test_same_position_and_alt_with_another_ref(tmp_path):
    counts, rows = _merge(tmp_path, [(20, "AT", "G", BitMap([7]), NONE, NONE, NONE)])
    assert counts == (0, 1)
    assert rows[2] == STORED[2]
    assert rows[3] == (20, "AT", "G", {4, 7}, set(), set(), set(), set())


@pytest.mark.parametrize("drop", [
    ("fail_bitmap",), ("fail_bitmap", "filtered_bitmap", "quality_pass_bitmap"),
])
def test_file_of_an_older_release(tmp_path, drop):
    counts, rows = _merge(tmp_path, [(30, "C", "T", BitMap([7]), NONE, NONE, NONE)], drop=drop)
    assert counts == (0, 1)
    lost = [i for i, name in enumerate(("fail", "filtered", "quality_pass"), 5) if f"{name}_bitmap" in drop]
    expected = [tuple(set() if i in lost else v for i, v in enumerate(r)) for r in STORED]
    expected[4] = (30, "C", "T", {7}, {1}, set(), set(), set())
    assert rows == expected


def test_no_file_yet(tmp_path):
    counts, rows = _merge(tmp_path, [(30, "C", "T", BitMap([7]), NONE, NONE, NONE)], stored=None)
    assert counts == (1, 0)
    assert rows == [(30, "C", "T", {7}, set(), set(), set(), set())]


def test_uncovered_samples_are_recomputed_in_every_row(tmp_path):
    techs = {0: BitMap([1, 2, 3, 4, 7])}
    _, rows = _merge(
        tmp_path, [(10, "A", "C", BitMap([7]), NONE, NONE, BitMap([7]))], min_covered=2, techs=techs,
    )
    assert [r[6] for r in rows] == [set(), {2, 3, 4, 7}, {1, 4, 7}, {1, 2, 3, 7}, {2, 3, 4, 7}]


def test_nothing_to_change_writes_nothing(tmp_path):
    assert _merge(tmp_path, []) == ((0, 0), None)
    done = [(10, "A", "C", {1}, set(), set(), {2}, {1})]
    assert _merge(tmp_path, [], done, min_covered=2, techs={0: BitMap([1, 2])}) == ((0, 0), None)


def test_recomputing_merges_the_same_rows(tmp_path):
    """With techs that no row can change, the result is that of the merge alone."""
    new = [
        (5, "G", "A", BitMap([7]), NONE, NONE, NONE),
        (20, "ATT", "G", BitMap([7]), NONE, NONE, BitMap([7])),
        (20, "A", "G", NONE, BitMap([7]), BitMap([8]), NONE),
        (40, "G", "T", NONE, NONE, BitMap([7]), NONE),
    ]
    new.sort(key=lambda r: (r[0], r[2]))
    stored = [(*r[:6], set(), r[7]) for r in STORED]
    expected = _merge(tmp_path, new, stored)
    assert expected[0] == (3, 1)
    (tmp_path / "out.parquet").unlink()
    assert _merge(tmp_path, new, stored, min_covered=1, techs={0: NONE}) == expected
    # Also if the stored file is not in order, which none written by afquery is
    _, rows = _merge(tmp_path, new, stored[::-1], min_covered=1, techs={0: NONE})
    assert [(r[0], r[2]) for r in rows] == [(r[0], r[2]) for r in expected[1]]
    assert sorted(map(str, rows)) == sorted(map(str, expected[1]))
