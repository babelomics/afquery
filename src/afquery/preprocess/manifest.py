import os
import warnings
from dataclasses import dataclass, field

from ..models import AfqueryWarning


@dataclass
class ParsedSample:
    sample_name: str
    sex: str               # 'male' | 'female'
    tech_name: str
    vcf_path: str          # absolute path
    phenotype_codes: list[str]
    padding_bp: int = 0


@dataclass
class ParsedTechnology:
    tech_name: str
    bed_path: str | None   # None = WGS


class ManifestError(ValueError):
    pass


# Longer than any human chromosome, so a larger value can only be a mistake
MAX_PADDING_BP = 250_000_000


def _parse_padding(raw: str, line_num: int) -> int:
    """Parse one padding_bp cell; empty means 0."""
    raw = raw.strip()
    if not raw:
        return 0
    if not (raw.isascii() and raw.isdigit()):
        raise ManifestError(
            f"Line {line_num}: invalid padding_bp '{raw}', must be an integer >= 0"
        )
    digits = raw.lstrip("0") or "0"
    if len(digits) > len(str(MAX_PADDING_BP)) or int(digits) > MAX_PADDING_BP:
        raise ManifestError(
            f"Line {line_num}: padding_bp '{raw}' exceeds the maximum of {MAX_PADDING_BP}"
        )
    return int(digits)


def parse_manifest(
    manifest_path: str,
    bed_dir: str | None = None,
) -> tuple[list[ParsedSample], list[ParsedTechnology]]:
    """Parse and validate a manifest TSV.

    The optional ``padding_bp`` column extends the capture regions of the technology
    by that many bases on each side, for that sample only. It is an integer >= 0, an
    empty cell means 0, and WGS samples admit only 0.
    """
    manifest_dir = os.path.dirname(os.path.abspath(manifest_path))

    # utf-8-sig drops the byte order mark that spreadsheets write. Kept, it would become
    # part of the first column name.
    with open(manifest_path, encoding="utf-8-sig") as f:
        lines = f.read().splitlines()

    if not lines:
        raise ManifestError("Manifest is empty")

    header = lines[0].split("\t")
    required_cols = {"sample_name", "sex", "tech_name", "vcf_path", "phenotype_codes"}
    missing = required_cols - set(header)
    if missing:
        raise ManifestError(f"Missing required columns: {', '.join(sorted(missing))}")

    # Unknown columns are ignored, so a near miss would silently disable the padding
    padding_cols = [col for col in header if col.strip().lower() == "padding_bp"]
    if padding_cols not in ([], ["padding_bp"]):
        raise ManifestError(
            "The optional padding column must appear once, named exactly 'padding_bp' "
            f"(found: {', '.join(repr(col) for col in padding_cols)})"
        )

    for col in header:
        if col != "padding_bp" and "pad" in col.lower():
            warnings.warn(
                f"Manifest column {col!r} is not recognised and is ignored. The column for "
                "sample padding is named 'padding_bp'.",
                AfqueryWarning, stacklevel=2,
            )

    col_idx = {col: i for i, col in enumerate(header)}

    samples: list[ParsedSample] = []
    seen_names: set[str] = set()
    tech_map: dict[str, ParsedTechnology] = {}
    tech_order: list[str] = []

    for line_num, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        parts = line.split("\t")

        sample_name = parts[col_idx["sample_name"]].strip()
        sex = parts[col_idx["sex"]].strip()
        tech_name = parts[col_idx["tech_name"]].strip()
        vcf_path_raw = parts[col_idx["vcf_path"]].strip()
        phenotype_raw = parts[col_idx["phenotype_codes"]].strip()

        if sex not in ("male", "female"):
            raise ManifestError(
                f"Line {line_num}: invalid sex '{sex}', must be 'male' or 'female'"
            )

        phenotype_codes = [c.strip() for c in phenotype_raw.split(",") if c.strip()]
        if not phenotype_codes:
            raise ManifestError(
                f"Line {line_num}: phenotype_codes is empty for sample '{sample_name}'"
            )

        if os.path.isabs(vcf_path_raw):
            vcf_path = vcf_path_raw
        else:
            vcf_path = os.path.join(manifest_dir, vcf_path_raw)
        if not os.path.exists(vcf_path):
            raise ManifestError(
                f"Line {line_num}: vcf_path does not exist: {vcf_path}"
            )

        if sample_name in seen_names:
            raise ManifestError(f"Duplicate sample_name: '{sample_name}'")
        seen_names.add(sample_name)

        if tech_name not in tech_map:
            if tech_name.upper() == "WGS":
                bed_path = None
            else:
                if bed_dir is None:
                    raise ManifestError(
                        f"bed_dir required for non-WGS technology '{tech_name}'"
                    )
                bed_path = os.path.join(bed_dir, f"{tech_name}.bed")
                if not os.path.exists(bed_path):
                    raise ManifestError(
                        f"BED file not found for technology '{tech_name}': {bed_path}"
                    )
            tech_map[tech_name] = ParsedTechnology(tech_name=tech_name, bed_path=bed_path)
            tech_order.append(tech_name)

        padding_bp = 0
        if padding_cols:
            # Editors drop trailing tabs, so an empty last cell may be missing altogether
            idx = col_idx["padding_bp"]
            padding_bp = _parse_padding(parts[idx] if idx < len(parts) else "", line_num)
            if padding_bp > 0 and tech_map[tech_name].bed_path is None:
                raise ManifestError(
                    f"Line {line_num}: padding_bp {padding_bp} is not valid for "
                    f"'{tech_name}', which has no capture regions; leave it empty or use 0"
                )

        samples.append(ParsedSample(
            sample_name=sample_name,
            sex=sex,
            tech_name=tech_name,
            vcf_path=vcf_path,
            phenotype_codes=phenotype_codes,
            padding_bp=padding_bp,
        ))

    technologies = [tech_map[name] for name in tech_order]
    return samples, technologies
