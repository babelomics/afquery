"""Working directories of create-db, and what a new run may take from an earlier one.

Files are named after sample ids, which are positions in the manifest, so files of
another manifest would silently give their genotypes to other samples. Two rules
prevent it. An earlier run is only continued with the same input. And each run works
in directories of its own, named after it: if an earlier one was killed but left
worker processes alive, or is still going, they fail instead of writing among the
new files. The variants are renamed into place at the end, and manifest.json, without
which the database cannot be read, is written last.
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

    ``work`` holds the ingested samples and ``built`` the variants, until ``publish``
    renames it to variants/.
    """

    def __init__(self, output_dir: str, tmp_root: str):
        self.output_dir = output_dir
        self.tmp_root = os.path.abspath(tmp_root)
        self.id = uuid.uuid4().hex
        self.variants = os.path.join(output_dir, "variants")
        self.work = self._work(self.id)
        self.built = self._built(self.id)
        self._run_file = os.path.join(output_dir, RUN_FILE)

    def _work(self, run_id: str) -> str:
        return os.path.join(self.tmp_root, f"create_{run_id}")

    def _built(self, run_id: str) -> str:
        return os.path.join(self.output_dir, f".variants_{run_id}")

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
        os.makedirs(self.work, exist_ok=True)
        if not self.published():
            os.makedirs(self.built, exist_ok=True)
        return resumed

    def published(self) -> bool:
        return _has_files(self.variants)

    def publish(self) -> None:
        if not self.published():
            if os.path.isdir(self.variants):
                shutil.rmtree(self.variants)
            for directory, _, files in os.walk(self.built):
                for name in files:
                    if name.endswith(".tmp"):  # half written by a run that was killed
                        os.remove(os.path.join(directory, name))
            os.rename(self.built, self.variants)

    def finish(self) -> None:
        """Clean up once manifest.json is written."""
        os.remove(self._run_file)
        shutil.rmtree(self.work, ignore_errors=True)
        self._remove_leftovers()

    def _remove_leftovers(self) -> None:
        for path in glob.glob(os.path.join(glob.escape(self.output_dir), ".variants_*")):
            shutil.rmtree(path, ignore_errors=True)
        for name in (".tmp_preprocess", OLD_UPDATE_DIR):
            shutil.rmtree(os.path.join(self.output_dir, name), ignore_errors=True)

    def _discard(self) -> None:
        # manifest.json first: from here on, nothing here can be read as a database
        _remove(os.path.join(self.output_dir, "manifest.json"))
        # Renamed first: a half deleted update must not be completed by --recover
        ready = os.path.join(self.output_dir, storage.READY_DIR)
        if os.path.isdir(ready):
            discarded = os.path.join(self.output_dir, OLD_UPDATE_DIR)
            shutil.rmtree(discarded, ignore_errors=True)
            os.rename(ready, discarded)
        previous = self._load()
        if previous is not None:
            for old in previous["ids"]:
                shutil.rmtree(os.path.join(previous["tmp_root"], f"create_{old}"), ignore_errors=True)
        # Before the variants, or what is left of them would pass for those of that run
        _remove(self._run_file)
        if os.path.isdir(self.variants):
            shutil.rmtree(self.variants)
        self._remove_leftovers()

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
            if self.published():
                refuse("that this version of afquery cannot continue")
            return
        if previous["tmp_root"] != self.tmp_root:
            refuse(f"whose temporary files are in {previous['tmp_root']}. Pass the same --tmp-dir")

        works = [self._work(old) for old in previous["ids"]]
        ingested = {name for work in works if os.path.isdir(work) for name in os.listdir(work)}
        all_read = ("consolidated" in ingested or self.published()
                    or any(_has_files(self._built(old)) for old in previous["ids"]))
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
