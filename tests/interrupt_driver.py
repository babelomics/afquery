"""Interrupt an update of a database at every step it takes and check what is left.

usage: interrupt_driver.py <workdir> <operation> <kill|error> <first step> <stride>

Run by test_interrupted_update.py in its own process. The steps are the file
operations inside the database, seen through an audit hook, plus the start and end of
each Parquet file. One run per step: a forked child performs the update and is killed
with SIGKILL, or gets an OSError as if the disk were full, at that step. Then the
database must give the answers from before the update or those from after it, or refuse
to answer, and adding another sample must work as if nothing had happened.
"""
import errno
import json
import os
import pickle
import shutil
import signal
import sys
import traceback
import warnings
from pathlib import Path

import afquery.preprocess.update as update
from afquery.database import Database
from afquery.preprocess.compact import compact_database
from afquery.preprocess.ingest import _ingest_worker
from afquery.storage import InterruptedUpdateError

# Imported here so that the children of every step do not have to
import cyvcf2  # noqa: F401
import duckdb
import pandas  # noqa: F401
import pyranges  # noqa: F401
import pyarrow.parquet as pq    # after afquery: it can load a libstdc++ too old for sqlite3

STEPS = {"open", "os.rename", "os.remove", "os.mkdir", "os.rmdir", "sqlite3.connect"}
CHROMS = {"chr1": 3_000_000, "chr2": 1_000_000, "chr3": 1_000_000}


def _ingest_inline(samples, vcf_paths, tmp_dir, genome_build, n_workers):
    # Without a process pool, to keep a run short
    for s, vcf in zip(samples, vcf_paths):
        _ingest_worker((s.sample_id, vcf, tmp_dir, s.sex, genome_build))


update.ingest_all = _ingest_inline

# DuckDB starts a thread per core on every connection, too much for thousands of them
_connect = duckdb.connect
duckdb.connect = lambda config=None: _connect(config={**(config or {}), "threads": 1})


def add(db, manifest):
    update.add_samples(db, str(manifest), threads=1, bed_dir=str(manifest.parent / "beds"))


def operation(name, work):
    return {
        "add": lambda db: add(db, work / "add.tsv"),
        "remove": lambda db: update.remove_samples(db, ["a", "w2"]),
        "compact": lambda db: compact_database(Path(db)),
        "metadata": lambda db: update.update_sample_metadata(db, [
            {"sample_name": "a", "field": "sex", "new_value": "male"},
            {"sample_name": "w", "field": "phenotype_codes", "new_value": "Q"},
        ]),
    }[name]


def answers(db):
    """Everything a query can say, by sample name. Rows nobody carries may be absent."""
    database = Database(db)
    found = {}
    for chrom, end in CHROMS.items():
        for sex in ("both", "male"):
            for r in database.query_region(chrom, 1, end, sex=sex):
                if r.AC or r.N_FAIL:
                    found[chrom, r.variant.pos, r.variant.alt, sex] = (
                        r.AC, r.AN, r.N_HET, r.N_HOM_ALT, r.N_HOM_REF, r.N_FAIL,
                        r.N_NO_COVERAGE, r.n_samples_eligible)
                    if sex == "both":
                        found[chrom, r.variant.pos, r.variant.alt] = [
                            (c.sample_name, c.genotype, c.phenotypes)
                            for c in database.variant_info(chrom, r.variant.pos)]
    found["samples"] = [(s["sample_name"], s["sex"], s["tech"]) for s in database.list_samples()]
    # The bits that compact has to clear are reported as errors until it does
    found["errors"] = [r.message for r in update.check_database(db)
                       if r.severity == "error" and "max sample_id" not in r.message]
    return found


def forked(function, *args):
    """Run in a child, because the libraries behind it must not be used before a fork."""
    read, write = os.pipe()
    pid = os.fork()
    if pid == 0:
        os.close(read)
        try:
            result = ("ok", function(*args))
        except InterruptedUpdateError as exc:
            result = ("refused", str(exc))
        except BaseException:
            result = ("failed", traceback.format_exc())
        with os.fdopen(write, "wb") as f:
            pickle.dump(result, f)
        os._exit(0)
    os.close(write)
    with os.fdopen(read, "rb") as f:
        data = f.read()
    os.waitpid(pid, 0)
    return pickle.loads(data)


def interrupted(run, db, stop, mode):
    """Run in a child up to the given step. Returns how it ended and the step's name."""
    read, write = os.pipe()
    pid = os.fork()
    if pid == 0:
        os.close(read)
        count = 0

        def step(name):
            nonlocal count
            count += 1
            if count == stop:
                os.write(write, name.encode())
                if mode == "kill":
                    os.kill(os.getpid(), signal.SIGKILL)
                raise OSError(errno.ENOSPC, "No space left on device (injected)")

        def hook(event, args):
            if event in STEPS and any(
                    isinstance(a, (str, os.PathLike)) and os.fspath(a).startswith(db)
                    for a in args[:2]):
                step(f"{event} {os.path.relpath(args[0], db)}")

        original = pq.write_table

        def write_table(table, path, **kwargs):
            step(f"before writing {path}")
            original(table, path, **kwargs)
            step(f"after writing {path}")

        pq.write_table = write_table
        sys.addaudithook(hook)
        try:
            run(db)
        except BaseException:
            os._exit(1)
        os._exit(0)
    os.close(write)
    with os.fdopen(read) as f:
        name = f.read()
    _, status = os.waitpid(pid, 0)
    return os.waitstatus_to_exitcode(status), name


def main(work, name, mode, first, stride):
    warnings.simplefilter("ignore")
    run = operation(name, work)
    source = str(work / "db")
    if name == "compact":
        source = str(work / "db_dirty")

    def fresh(label):
        db = str(work / f"{name}_{mode}_{first}_{label}")
        shutil.rmtree(db, ignore_errors=True)
        shutil.copytree(source, db)
        return db

    def expect_ok(result):
        if result[0] != "ok":
            raise SystemExit(f"{result[0]}: {result[1]}")
        return result[1]

    states, follow = {}, {}
    for label in ("before", "after"):
        db = fresh(label)
        if label == "after":
            expect_ok(forked(run, db))
        states[label] = expect_ok(forked(answers, db))
        assert not states[label]["errors"], states[label]["errors"]
        expect_ok(forked(add, db, work / "next.tsv"))
        follow[label] = expect_ok(forked(answers, db))
    if name != "compact":
        assert states["before"] != states["after"]

    seen = {"before": 0, "after": 0, "refused": 0}
    problems = []
    stop = first
    while True:
        db = fresh("run")
        code, step = interrupted(run, db, stop, mode)
        if not step:
            assert code == 0 and forked(answers, db) == ("ok", states["after"])
            break
        outcome, found = forked(answers, db)
        this, stop = stop, stop + stride
        if outcome == "ok":
            state = next((s for s in ("after", "before") if found == states[s]), None)
            if state is None or (code == 0 and state != "after"):
                problems.append(f"step {this} ({step}): wrong answers {found}")
                continue
        elif outcome == "refused":
            state = "refused"
        else:
            problems.append(f"step {this} ({step}): {found}")
            continue
        seen[state] += 1
        # The next update completes or discards this one by itself
        outcome, found = forked(add, db, work / "next.tsv")
        if outcome == "ok":
            outcome, found = forked(answers, db)
        if outcome != "ok" or found != follow["after" if state == "refused" else state]:
            problems.append(f"step {this} ({step}), {state}: next update: {outcome} {found}")
        left = [p for p in os.listdir(db) if p.startswith(".update")]
        if left:
            problems.append(f"step {this} ({step}): left {left}")
    print(json.dumps({"steps": sum(seen.values()), "seen": seen, "problems": problems}))


if __name__ == "__main__":
    main(Path(sys.argv[1]), *sys.argv[2:4], *map(int, sys.argv[4:6]))
