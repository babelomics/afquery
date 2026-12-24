"""Working directories of create-db, and what a new run may take from an earlier one.

Files are named after sample ids, which are positions in the manifest, so files of
another manifest would silently give their genotypes to other samples. Two rules
prevent it. An earlier run is only continued with the same input. And each run works
in directories of its own, named after it: if an earlier one was killed but left
worker processes alive, or is still going, they fail instead of writing among the
new files. Everything is renamed into place at the end, with manifest.json, without
which the database cannot be read, as the last file.
"""
import glob
import json
import os
import shutil
import uuid

from .. import storage

RUN_FILE = ".create_run.json"
OLD_UPDATE_DIR = ".update_discarded"


class ExistingDatabaseError(ValueError):
    """The output directory holds a database, or part of one made from other input."""


def describe_run(samples, technologies, vcf_paths: list[str], **parameters) -> dict:
    """All that the files written by a run depend on, except the content of the VCFs."""
    tech_names = {t.tech_id: t.tech_name for t in technologies}
    rows = []
    for sample, vcf in zip(samples, vcf_paths):
        stat = os.stat(vcf)
        rows.append([sample.sample_name, sample.sex, tech_names[sample.tech_id],
                     os.path.abspath(vcf), stat.st_size, stat.st_mtime_ns])
    return {"parameters": parameters, "samples": rows}


class Workspace:
    """Directories of one run of create-db.

    ``work`` holds the ingested samples and ``built`` the new database, until
    ``publish`` moves its files to the output directory.
    """

    def __init__(self, output_dir: str, tmp_root: str):
        self.output_dir = output_dir
        self.tmp_root = os.path.abspath(tmp_root)
        self.id = uuid.uuid4().hex
        self.work = self._work(self.id)
        self.built = self._built(self.id)
        self._run_file = os.path.join(output_dir, RUN_FILE)

    def _work(self, run_id: str) -> str:
        return os.path.join(self.tmp_root, f"create_{run_id}")

    def _built(self, run_id: str) -> str:
        return os.path.join(self.output_dir, f".create_{run_id}")

    def start(self, run: dict, force: bool) -> bool:
        """Prepare the directories. True if they hold results of an earlier run."""
        previous = None
        if force:
            self._discard()
        else:
            previous = self._load()
            self._check(run, previous)
        os.makedirs(self.output_dir, exist_ok=True)
        resumed = False
        if previous is None:
            self._save(run, [self.id])
        else:
            # Dying between these steps is safe: both names are on file until the end
            self._save(run, [self.id, *previous["ids"]])
            for old in previous["ids"]:
                for source, target in ((self._work(old), self.work), (self._built(old), self.built)):
                    if os.path.isdir(source):
                        os.rename(source, target)
                        resumed = True
            self._save(run, [self.id])
        # A run that dies while publishing has already moved its variants
        self.variants_done = previous is not None and self._variants_in_place()
        os.makedirs(self.work, exist_ok=True)
        os.makedirs(os.path.join(self.built, "capture"), exist_ok=True)
        if not self.variants_done:
            os.makedirs(os.path.join(self.built, "variants"), exist_ok=True)
        return resumed

    def _variants_in_place(self) -> bool:
        return _has_files(os.path.join(self.output_dir, "variants"))

    def publish(self) -> None:
        """Move the finished files to the output directory and clean up.

        If another create-db has replaced this one meanwhile, ``built`` is gone or
        the output is taken, and this fails before manifest.json is in place.
        """
        current = self._load()
        if (current is None or current["ids"][0] != self.id
                or os.path.exists(os.path.join(self.output_dir, "manifest.json"))
                or self._variants_in_place() != self.variants_done):
            raise ExistingDatabaseError(f"Another create-db is writing to {self.output_dir}.")
        if not self.variants_done:
            for directory, _, files in os.walk(os.path.join(self.built, "variants")):
                for name in files:
                    if name.endswith(".tmp"):  # half written by a run that was killed
                        os.remove(os.path.join(directory, name))
            self._put("variants")
        for name in ("capture", "metadata.sqlite", "manifest.json"):
            self._put(name)
        _remove(self._run_file)
        shutil.rmtree(self.work, ignore_errors=True)
        self._remove_leftovers()

    def _put(self, name: str) -> None:
        source, target = os.path.join(self.built, name), os.path.join(self.output_dir, name)
        # Another create-db may have removed `built` and published its own files
        if not os.path.exists(source):
            raise ExistingDatabaseError(f"Another create-db is writing to {self.output_dir}.")
        if os.path.isdir(target):
            shutil.rmtree(target)
        os.replace(source, target)

    def _remove_leftovers(self) -> None:
        for path in glob.glob(os.path.join(glob.escape(self.output_dir), ".create_*")):
            shutil.rmtree(path, ignore_errors=True)
        for name in (".tmp_preprocess", OLD_UPDATE_DIR):
            shutil.rmtree(os.path.join(self.output_dir, name), ignore_errors=True)

    def _discard(self) -> None:
        # The record of a run first: it must not be taken for that of what is left here
        previous = self._load()
        _remove(self._run_file)
        # From here on, nothing here can be read as a database
        _remove(os.path.join(self.output_dir, "manifest.json"))
        # Renamed first: a half deleted update must not be completed by --recover
        ready = os.path.join(self.output_dir, storage.READY_DIR)
        if os.path.isdir(ready):
            discarded = os.path.join(self.output_dir, OLD_UPDATE_DIR)
            shutil.rmtree(discarded, ignore_errors=True)
            os.rename(ready, discarded)
        if previous is not None:
            for old in previous["ids"]:
                shutil.rmtree(os.path.join(previous["tmp_root"], f"create_{old}"), ignore_errors=True)
        # A run that is publishing right now has no files left to put in place after
        # this, and what it has already put there is removed next
        self._remove_leftovers()
        variants = os.path.join(self.output_dir, "variants")
        if os.path.isdir(variants):
            shutil.rmtree(variants)
        _remove(os.path.join(self.output_dir, "manifest.json"))

    def _load(self) -> dict | None:
        try:
            with open(self._run_file) as f:
                return json.load(f)
        except FileNotFoundError:
            return None

    def _save(self, run: dict, ids: list[str]) -> None:
        with open(self._run_file + ".tmp", "w") as f:
            json.dump({"ids": ids, "tmp_root": self.tmp_root, **run}, f)
        os.replace(self._run_file + ".tmp", self._run_file)

    def _check(self, run: dict, previous: dict | None) -> None:
        """Raise ExistingDatabaseError unless `run` can start or continue here."""
        if os.path.exists(os.path.join(self.output_dir, "manifest.json")):
            raise ExistingDatabaseError(
                f"{self.output_dir} already holds a database. Use --force to replace it, or "
                "update-db to add samples to it."
            )

        def refuse(reason: str):
            raise ExistingDatabaseError(
                f"{self.output_dir} holds an unfinished database {reason}. "
                "Use --force to restart from scratch."
            )

        if previous is None:
            if self._variants_in_place():
                refuse("that this version of afquery cannot continue")
            return
        if previous["tmp_root"] != self.tmp_root:
            refuse(f"whose temporary files are in {previous['tmp_root']}. Pass the same --tmp-dir")

        works = [self._work(old) for old in previous["ids"]]
        ingested = {name for work in works if os.path.isdir(work) for name in os.listdir(work)}
        all_read = ("consolidated" in ingested or self._variants_in_place()
                    or any(_has_files(os.path.join(self._built(old), "variants")) for old in previous["ids"]))
        if not ingested and not all_read:
            return
        if previous["parameters"] != run["parameters"]:
            refuse("made with other options")
        if [row[:4] for row in previous["samples"]] != [row[:4] for row in run["samples"]]:
            refuse("made from another manifest")
        for sample_id, (old, new) in enumerate(zip(previous["samples"], run["samples"])):
            # A VCF that failed can be corrected: it has not been read yet
            if old != new and (all_read or f"sample_{sample_id}.parquet" in ingested):
                refuse(f"and the VCF of sample {new[0]} has changed since it was read")


def _has_files(directory: str) -> bool:
    return any(files for _, _, files in os.walk(directory))


def _remove(path: str) -> None:
    if os.path.exists(path):
        os.remove(path)
