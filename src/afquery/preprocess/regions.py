import warnings
from collections.abc import Collection

from ..capture import BedError, CaptureIndex, describe_capture_problem
from ..models import AfqueryWarning, Technology
from .manifest import ManifestError


def build_capture_indices(
    technologies: list[Technology],
    capture_dir: str,
    padded_tech_ids: Collection[int] = (),
) -> None:
    """Build and save one index per technology.

    The stored regions are those of the BED: padding belongs to the samples and is
    applied by queries. ``padded_tech_ids`` are the technologies with padded samples.
    """
    for tech in technologies:
        if tech.bed_path is None:
            idx = CaptureIndex.wgs()
        else:
            try:
                idx = CaptureIndex.from_bed(tech.bed_path)
            except BedError as exc:
                raise ManifestError(
                    f"Invalid BED for technology {tech.tech_name!r}: {exc}"
                ) from exc
            problem = describe_capture_problem(idx, tech.tech_name)
            if problem is not None:
                # warnings, not logger: this is also reached from the Python API via
                # update.py, where a logger message is invisible unless the caller
                # configured a handler. "Your allele frequencies will be wrong" has to
                # surface on both paths.
                warnings.warn(
                    f"{problem} (BED: {tech.bed_path})", AfqueryWarning, stacklevel=2,
                )
        path = f"{capture_dir}/tech_{tech.tech_id}.pickle"
        if tech.tech_id in padded_tech_ids:
            idx.save_for_padded_samples(path)
        else:
            idx.save(path)
