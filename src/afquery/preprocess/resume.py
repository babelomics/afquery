"""What create-db may continue: only its own unfinished run, with the same input.

Files are named after sample ids, which are positions in the manifest, so files of
another manifest would silently give their genotypes to other samples.
"""
import glob
import json
import os

RUN_FILE = ".create_run.json"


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


def _load(directory: str) -> dict | None:
    try:
        with open(os.path.join(directory, RUN_FILE)) as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def save_run(run: dict, *directories: str) -> None:
    for directory in directories:
        path = os.path.join(directory, RUN_FILE)
        with open(path + ".tmp", "w") as f:
            json.dump(run, f)
        os.replace(path + ".tmp", path)


def check_can_create(run: dict, output_dir: str, tmp_dir: str) -> None:
    """Raise ExistingDatabaseError unless `run` can start or continue in these directories."""
    if os.path.exists(os.path.join(output_dir, "manifest.json")):
        raise ExistingDatabaseError(
            f"{output_dir} already holds a database. Use --force to replace it, or "
            "update-db to add samples to it."
        )

    ingested = {
        int(os.path.basename(path)[len("sample_"):-len(".parquet")])
        for path in glob.glob(os.path.join(tmp_dir, "sample_*.parquet"))
    }
    consolidated = os.path.isdir(os.path.join(tmp_dir, "consolidated"))
    built = any(files for _, _, files in os.walk(os.path.join(output_dir, "variants")))

    def refuse(reason: str):
        raise ExistingDatabaseError(
            f"{output_dir} holds an unfinished database {reason}. "
            "Use --force to restart from scratch."
        )

    for directory, used in ((tmp_dir, ingested or consolidated), (output_dir, built)):
        if not used:
            continue
        previous = _load(directory)
        if previous is None:
            refuse("made by another version of afquery or with another --tmp-dir")
        if previous["parameters"] != run["parameters"]:
            refuse("made with other options")
        if [row[:4] for row in previous["samples"]] != [row[:4] for row in run["samples"]]:
            refuse("made from another manifest")
        for sample_id, (old, new) in enumerate(zip(previous["samples"], run["samples"])):
            # A VCF that failed can be corrected: it has not been read yet
            if old != new and (consolidated or built or sample_id in ingested):
                refuse(f"and the VCF of sample {new[0]} has changed since it was read")
