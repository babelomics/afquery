"""All-or-nothing changes to a database made of many files.

Adding or removing samples touches Parquet files, capture indices, metadata.sqlite
and manifest.json, which no filesystem can replace in one step. Applying half of such
a change gives wrong answers without notice: calls stored under a sample_id that the
next update hands to somebody else, or samples whose calls are gone but still count
as homozygous reference. So the change goes through two directories in the database:

``.update_staging``
    Complete new versions of the files that change, written while the database keeps
    working untouched. An update that stops here never happened, and the directory is
    deleted by the next one.
``.update_ready``
    The same directory, renamed once everything in it is on disk. That rename is the
    commit. The files are then put in place, which can be repeated from any point, and
    queries are refused until it ends (see storage.check_readable).

metadata.sqlite is not replaced: its new contents are copied in one transaction. The
lock that keeps other updates out belongs to that file, and network filesystems such as
BeeGFS refuse to rename over a locked one.

manifest.json is removed before the first file is moved and put back last, so that
releases that do not know about ``.update_ready`` cannot open the database either.
metadata.sqlite goes before the Parquet files because those releases can still compact
the database meanwhile, which deletes the calls of samples not registered in it.
"""

import contextlib
import errno
import logging
import os
import shutil
import sqlite3
import tempfile
from collections.abc import Iterator
from pathlib import Path

from .. import storage
from ..storage import UpdateError

logger = logging.getLogger(__name__)

METADATA = "metadata.sqlite"
MANIFEST = "manifest.json"


# Conditions that whoever runs the update can correct, unlike a bug
_WRITE_ERRORS = {errno.ENOSPC, errno.EDQUOT, errno.EFBIG, errno.EROFS, errno.EACCES, errno.EPERM}


def fsync_file(path: Path | str) -> None:
    """Flush a written file to disk."""
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _fsync_dir(path: Path) -> None:
    # Not every filesystem supports it, and none needs it for correctness after a
    # killed process, only after a power cut
    with contextlib.suppress(OSError):
        fsync_file(path)


@contextlib.contextmanager
def replacing(path: Path | str) -> Iterator[str]:
    """Give a temporary path to write, which replaces ``path`` once complete."""
    tmp_path = f"{path}.tmp"
    try:
        yield tmp_path
        fsync_file(tmp_path)
        os.replace(tmp_path, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(tmp_path)
        raise


def _check_writable(directory: Path) -> None:
    """Raise UpdateError if files cannot be created in a directory, if it exists."""
    if not directory.exists():
        return
    try:
        # Not os.access, which knows nothing about quotas or read-only mounts
        with tempfile.NamedTemporaryFile(dir=directory, prefix=".afquery_"):
            pass
    except OSError as exc:
        raise UpdateError(f"Cannot write in {directory}: {exc.strerror}") from exc


def _lock(con: sqlite3.Connection) -> None:
    """Take the write lock of metadata.sqlite, which dies with the process."""
    try:
        con.execute("BEGIN IMMEDIATE")
    except sqlite3.OperationalError as exc:
        if "locked" in str(exc):
            raise UpdateError("Another update is running on this database.") from exc
        raise UpdateError(f"Cannot write to the database: {exc}") from exc


@contextlib.contextmanager
def exclusive_access(db_dir: str | Path) -> Iterator[sqlite3.Connection]:
    """Keep other updates out, after completing or discarding an interrupted one.

    Yields the connection to metadata.sqlite that holds the lock, inside an open
    transaction. Queries are not blocked. Inside the block, metadata.sqlite must only
    be opened through sqlite3: closing any other descriptor of it drops the lock.
    """
    db = Path(db_dir)
    if not (db / METADATA).exists():
        raise UpdateError(f"{db} is not an afquery database: it has no {METADATA}")
    con = sqlite3.connect(db / METADATA)
    try:
        _lock(con)
        if storage.update_pending(db):
            _apply(db, con)
            logger.warning("[update] Completed an update that had been interrupted.")
        shutil.rmtree(db / storage.STAGING_DIR, ignore_errors=True)
        yield con
    except (OSError, sqlite3.OperationalError) as exc:
        if isinstance(exc, OSError) and exc.errno not in _WRITE_ERRORS:
            raise
        if storage.update_pending(db):
            message = (f"The update is ready but its files could not be put in place: {exc}. "
                       f"Correct it first. {storage.recovery_hint(db)}")
        else:
            message = f"{exc}. The update was not completed. The database is still valid."
        raise UpdateError(message) from exc
    finally:
        con.close()


def recover_update(db_dir: str | Path) -> bool:
    """Complete an interrupted update, if there is one. Returns whether there was."""
    pending = storage.update_pending(db_dir)
    with exclusive_access(db_dir):
        pass
    return pending


class StagedUpdate:
    """New versions of the files of a database, invisible until :meth:`commit`.

    ``con`` is a connection to a copy of metadata.sqlite. Every other file is written
    to ``path(name)``, where ``name`` is its path inside the database.
    """

    def __init__(self, db: Path, lock: sqlite3.Connection):
        self._db = db
        self._lock = lock
        # Found out now rather than after hours of ingestion
        for directory in (db, db / "variants", db / "capture"):
            _check_writable(directory)
        self._staging = db / storage.STAGING_DIR
        self._staging.mkdir()
        # Not with shutil: see exclusive_access about other descriptors
        source = sqlite3.connect(db / METADATA)
        self.con = sqlite3.connect(self._staging / METADATA)
        try:
            source.backup(self.con)
        finally:
            source.close()

    def path(self, name: str | Path) -> Path:
        """Where to write the new version of a file, creating its directory."""
        path = self._staging / name
        path.parent.mkdir(parents=True, exist_ok=True)
        return path

    def path_for(self, current: str | Path) -> Path:
        """Like :meth:`path`, given the file of the database that is replaced."""
        return self.path(Path(current).relative_to(self._db))

    def commit(self) -> None:
        """Make the update permanent and put its files in place."""
        self.con.commit()
        self.con.close()
        # Failing after the rename below would leave the database unreadable until
        # somebody corrects the permissions and completes the update
        for path in {self._db / p.relative_to(self._staging).parent for p in _files(self._staging)}:
            _check_writable(path)
        for path in _files(self._staging):
            fsync_file(path)
        for path in [p for p in self._staging.rglob("*") if p.is_dir()] + [self._staging]:
            _fsync_dir(path)
        os.rename(self._staging, self._db / storage.READY_DIR)
        _fsync_dir(self._db)
        try:
            _apply(self._db, self._lock)
        except UpdateError:
            # Another update took the lock right after the changes were saved. If it has
            # already completed this one, there is nothing to report.
            if storage.update_pending(self._db):
                raise


@contextlib.contextmanager
def staged_update(db_dir: str | Path) -> Iterator[StagedUpdate]:
    """Exclusive access to a database plus an update that is discarded unless committed."""
    db = Path(db_dir)
    with exclusive_access(db) as lock:
        staged = None
        try:
            staged = StagedUpdate(db, lock)
            yield staged
        finally:
            if staged is not None:
                staged.con.close()
            shutil.rmtree(db / storage.STAGING_DIR, ignore_errors=True)


def _files(directory: Path) -> list[Path]:
    return sorted(p for p in directory.rglob("*") if p.is_file())


def _copy_contents(source: Path, con: sqlite3.Connection) -> None:
    """Replace every table of ``con``, inside its open transaction, with those of a file."""
    src = sqlite3.connect(source)
    try:
        objects = src.execute(
            "SELECT type, name, sql FROM sqlite_master"
            " WHERE name NOT LIKE 'sqlite_%' ORDER BY type = 'table' DESC"
        ).fetchall()
        for kind, name, sql in objects:
            if kind != "table":
                con.execute(sql)    # indexes went away with their tables
                continue
            con.execute(f'DROP TABLE IF EXISTS "{name}"')
            con.execute(sql)
            rows = src.execute(f'SELECT * FROM "{name}"')
            marks = ", ".join("?" * len(rows.description))
            con.executemany(f'INSERT INTO "{name}" VALUES ({marks})', rows)
        # Next automatic keys, which exist only if some table has them
        if src.execute("SELECT 1 FROM sqlite_master WHERE name = 'sqlite_sequence'").fetchone():
            con.execute("DELETE FROM sqlite_sequence")
            con.executemany("INSERT INTO sqlite_sequence VALUES (?, ?)",
                            src.execute("SELECT name, seq FROM sqlite_sequence"))
    finally:
        src.close()


def _apply(db: Path, con: sqlite3.Connection) -> None:
    """Put the files of a committed update in place. Can be repeated from any point.

    ``con`` holds the lock and holds it again at the end.
    """
    ready = db / storage.READY_DIR
    con.execute("PRAGMA busy_timeout = 60000")    # queries block the commit briefly
    # The manifest is moved last. Without it there is nothing left but cleaning up.
    while (ready / MANIFEST).exists():
        manifest = (ready / MANIFEST).read_bytes()
        if (ready / METADATA).exists():
            (db / MANIFEST).unlink(missing_ok=True)
            _fsync_dir(db)
            _copy_contents(ready / METADATA, con)
            con.commit()
            # The commit released the lock. Another process may have taken it in between
            # and completed this update, and even left another one unfinished.
            _lock(con)
            if not (ready / MANIFEST).exists() or (ready / MANIFEST).read_bytes() != manifest:
                continue
            (ready / METADATA).unlink(missing_ok=True)
        parents = set()
        for path in _files(ready):
            name = path.relative_to(ready)
            if name == Path(MANIFEST):
                continue
            target = db / name
            target.parent.mkdir(parents=True, exist_ok=True)
            os.replace(path, target)
            parents.update((target.parent, target.parent.parent))
        for parent in parents:
            _fsync_dir(parent)
        os.replace(ready / MANIFEST, db / MANIFEST)
        _fsync_dir(db)
    if ready.exists():
        shutil.rmtree(ready)
