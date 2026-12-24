import json
import sqlite3
from bisect import bisect_left
import warnings
from pathlib import Path
from typing import NamedTuple

from pyroaring import BitMap

from . import storage
from .bitmaps import deserialize
from .capture import (
    CaptureIndex, describe_capture_problem, load_capture_indices, load_sample_padding,
)
from .constants import normalize_allele, normalize_chrom, ALL_CHROMS, CHROM_ORDER
from .models import AfqueryWarning, QueryParams, QueryResult, SampleCarrier, VariantKey, Sample, Technology, SampleFilter
from .ploidy import classify_carriers, is_par, split_ploidy

BATCH_IN_THRESHOLD = 10_000


class SiteEvidence(NamedTuple):
    """Carriers of any allele at one position, pooled across its Parquet rows.

    ``carried`` and ``copies`` are threshold layers used to sum AC over every
    allele of the position without keeping one bitmap per allele. Layer k holds
    the samples whose count exceeds k. ``carried`` counts the alleles a sample
    carries (het or hom), which is what a haploid sample adds to the alleles of
    the site; ``copies`` counts allele copies (1 per het, 2 per hom), which is
    what a diploid sample adds. Summing ``|layer & S|`` over the layers gives
    the total count over the samples S.
    """
    pass_bm: BitMap
    carrier_bm: BitMap
    fail_bm: BitMap
    quality_pass_bm: "BitMap | None"
    carried: tuple[BitMap, ...] = ()
    copies: tuple[BitMap, ...] = ()


class VariantStats(NamedTuple):
    AC: int
    AN: int
    N_HET: int
    N_HOM_ALT: int
    N_HEMI: int
    N_HOM_REF: int
    N_FAIL: int
    N_NO_COVERAGE: int
    AC_REF: int


def _add_to_layers(layers: list[BitMap], bm: BitMap) -> None:
    """Add one to the count of every sample in ``bm`` (see SiteEvidence)."""
    carry = bm
    for i in range(len(layers)):
        if not carry:
            return
        nxt = layers[i] & carry
        layers[i] = layers[i] | carry
        carry = nxt
    if carry:
        layers.append(BitMap(carry))


def _parse_schema_version(s: str) -> tuple[int, ...]:
    try:
        return tuple(int(p) for p in s.split("."))
    except (ValueError, AttributeError):
        return (0,)


class QueryEngine:
    def __init__(self, db_path: str):
        self._db = Path(db_path)
        self._state = storage.file_state(self._db)
        storage.check_readable(self._db)
        self._manifest = json.loads((self._db / "manifest.json").read_text())
        self._genome_build = self._manifest["genome_build"]
        self._schema_version = self._manifest.get("schema_version", "1.0")
        self._has_coverage_data = _parse_schema_version(self._schema_version) >= (3, 0)
        self._coverage_filter = self._manifest.get("coverage_filter", {})

        con = sqlite3.connect(self._db / "metadata.sqlite")

        # Load precomputed bitmaps
        self._bitmaps: dict[str, dict[str, BitMap]] = {}
        for btype, bkey, bdata in con.execute(
            "SELECT bitmap_type, bitmap_key, bitmap_data FROM precomputed_bitmaps"
        ).fetchall():
            self._bitmaps.setdefault(btype, {})[bkey] = deserialize(bytes(bdata))

        # Load samples and technologies
        padding = load_sample_padding(con)
        samples = [
            Sample(r[0], r[1], r[2], r[3], padding.get(r[0], 0))
            for r in con.execute(
                "SELECT sample_id, sample_name, sex, tech_id FROM samples"
            ).fetchall()
        ]
        techs = [
            Technology(r[0], r[1], r[2])
            for r in con.execute(
                "SELECT tech_id, tech_name, bed_path FROM technologies"
            ).fetchall()
        ]

        # Phenotype cache: sample_id → list of phenotype codes
        self._sample_phenotypes: dict[int, list[str]] = {}
        for row in con.execute(
            "SELECT sample_id, phenotype_code FROM sample_phenotype"
        ).fetchall():
            self._sample_phenotypes.setdefault(row[0], []).append(row[1])

        con.close()

        self._samples = samples
        self._samples_by_id: dict[int, Sample] = {s.sample_id: s for s in samples}
        self._tech_map = {t.tech_id: t for t in techs}
        sex_bms = self._bitmaps.get("sex", {})
        self._male_bm = sex_bms.get("male", BitMap())
        self._female_bm = sex_bms.get("female", BitMap())
        self._capture = load_capture_indices(techs, str(self._db / "capture"))
        for tech_id, capture_idx in self._capture.items():
            problem = describe_capture_problem(
                capture_idx, self._tech_map[tech_id].tech_name
            )
            if problem is not None:
                warnings.warn(problem, AfqueryWarning, stacklevel=2)
        self._tech_bitmaps = self._bitmaps.get("tech", {})
        self._all_samples_bm = BitMap(s.sample_id for s in self._samples)
        self._tech_name_to_id: dict[str, str] = {
            t.tech_name: str(t.tech_id) for t in self._tech_map.values()
        }

        # Cache which chroms use partitioned storage (variants/{chrom}/ directory)
        self._variants_dir = self._db / "variants"
        self._partitioned_chroms: set[str] = storage.partitioned_chroms(self._variants_dir)
        self._flat_chroms: set[str] = storage.flat_chroms(self._variants_dir)
        self._all_known_chroms: set[str] = self._partitioned_chroms | self._flat_chroms

        # Precompute covered bitmap for positions where ALL technologies cover (common case)
        # For each tech, store its bitmap; also precompute the union of all WGS tech bitmaps
        self._covered_all_bm: BitMap = BitMap()
        for tech_id, capture_idx in self._capture.items():
            if capture_idx.is_always_covered:
                bm = self._tech_bitmaps.get(str(tech_id), BitMap())
                self._covered_all_bm |= bm

        # Targeted (non-WGS) technologies only. The per-position loops below run once
        # per queried position, so the WGS ones are skipped here rather than re-tested
        # on every iteration — they are already folded into _covered_all_bm.
        self._targeted_capture: dict[int, CaptureIndex] = {
            tech_id: capture_idx
            for tech_id, capture_idx in self._capture.items()
            if not capture_idx.is_always_covered
        }

        # Per targeted technology: its distinct sample paddings in ascending order and,
        # for each, the samples with at least that padding. If a position is covered
        # with some padding it is also covered with any larger one, so the smallest
        # that covers it selects all its eligible samples at once.
        by_padding: dict[int, dict[int, BitMap]] = {}
        for sample in samples:
            if sample.padding_bp > 0:
                by_padding.setdefault(sample.tech_id, {}).setdefault(
                    sample.padding_bp, BitMap()).add(sample.sample_id)
        self._padding_levels: list[tuple[CaptureIndex, list[int], list[BitMap]]] = []
        for tech_id, capture_idx in self._targeted_capture.items():
            groups = by_padding.get(tech_id, {})
            unpadded = self._tech_bitmaps.get(str(tech_id), BitMap()) - BitMap.union(
                BitMap(), *groups.values())
            if unpadded or not groups:
                groups[0] = unpadded
            paddings = sorted(groups)
            at_least = [groups[p] for p in paddings]
            for i in range(len(at_least) - 2, -1, -1):
                at_least[i] = at_least[i] | at_least[i + 1]
            self._padding_levels.append((capture_idx, paddings, at_least))

        # Everything read above must belong together
        storage.check_readable(self._db)
        if storage.file_state(self._db) != self._state:
            raise storage.InterruptedUpdateError(
                f"{self._db} was updated while it was being opened. Try again."
            )

        # Cache parquet glob patterns per chrom (avoids filesystem scan on every query)
        self._glob_cache: dict[str, str | None] = {}

    def check_unchanged(self) -> None:
        """Raise InterruptedUpdateError if the samples changed since this was created.

        The samples and their metadata are kept in memory while the calls are read from
        disk every time, so after an update made by somebody else they do not match.
        """
        state = storage.file_state(self._db)
        if state == self._state:
            return
        storage.check_readable(self._db)
        current = QueryEngine(str(self._db))

        def contents(engine):
            manifest = {k: v for k, v in engine._manifest.items() if k != "last_compact"}
            return (manifest, engine._samples, engine._tech_map, engine._bitmaps,
                    engine._sample_phenotypes)

        if contents(current) != contents(self):
            raise storage.InterruptedUpdateError(
                f"{self._db} was updated after it was opened. Open it again, and discard "
                "any output being written."
            )
        self._state = current._state    # only compacted

    # ------------------------------------------------------------------
    # Private helpers
    # ------------------------------------------------------------------

    def _validate_sample_filter(self, sf: SampleFilter) -> None:
        ph_bms = self._bitmaps.get("phenotype", {})
        for code in sf.phenotype_include:
            if code not in ph_bms:
                warnings.warn(
                    f"Phenotype {code!r} not in database — include will match 0 samples.",
                    AfqueryWarning, stacklevel=4,
                )
        for code in sf.phenotype_exclude:
            if code not in ph_bms:
                warnings.warn(
                    f"Phenotype {code!r} not in database — exclude has no effect.",
                    AfqueryWarning, stacklevel=4,
                )
        for name in sf.tech_include:
            if name not in self._tech_name_to_id:
                warnings.warn(
                    f"Technology {name!r} not in database — include will match 0 samples.",
                    AfqueryWarning, stacklevel=4,
                )
        for name in sf.tech_exclude:
            if name not in self._tech_name_to_id:
                warnings.warn(
                    f"Technology {name!r} not in database — exclude has no effect.",
                    AfqueryWarning, stacklevel=4,
                )
        if sf.sex not in ("male", "female", "both"):
            raise ValueError(f"Invalid sex {sf.sex!r}. Must be 'male', 'female', or 'both'.")

    def _build_sample_bitmap(self, sf: SampleFilter) -> BitMap:
        """Construye bitmap de samples elegibles según filtros de fenotipo, sexo y tecnología."""
        self._validate_sample_filter(sf)
        # --- Fenotipo ---
        ph_bms = self._bitmaps.get("phenotype", {})
        if sf.phenotype_include:
            ph_bm = BitMap()
            for code in sf.phenotype_include:
                if code in ph_bms:
                    ph_bm |= ph_bms[code]
        else:
            ph_bm = BitMap(self._all_samples_bm)  # copia, todas las muestras
        for code in sf.phenotype_exclude:
            if code in ph_bms:
                ph_bm -= ph_bms[code]

        # --- Sexo ---
        sex_bms = self._bitmaps.get("sex", {})
        if sf.sex == "both":
            sex_bm = sex_bms.get("male", BitMap()) | sex_bms.get("female", BitMap())
        else:
            sex_bm = sex_bms.get(sf.sex, BitMap())

        # --- Tecnología (nivel de sample; cobertura por posición sigue en _compute_eligible) ---
        tech_bms = self._bitmaps.get("tech", {})
        if sf.tech_include or sf.tech_exclude:
            if sf.tech_include:
                tech_bm = BitMap()
                for name in sf.tech_include:
                    tid = self._tech_name_to_id.get(name)
                    if tid and tid in tech_bms:
                        tech_bm |= tech_bms[tid]
            else:
                tech_bm = BitMap(self._all_samples_bm)
            for name in sf.tech_exclude:
                tid = self._tech_name_to_id.get(name)
                if tid and tid in tech_bms:
                    tech_bm -= tech_bms[tid]
        else:
            tech_bm = self._all_samples_bm  # sin copia — solo lectura en la intersección

        result_bm = ph_bm & sex_bm & tech_bm
        if len(result_bm) == 0:
            warnings.warn(
                "Sample filter produces an empty eligible set — all queries will return AN=0. "
                "Check that include/exclude filters are not contradictory.",
                AfqueryWarning, stacklevel=3,
            )
        return result_bm

    def _techs_below(
        self, evidence: BitMap, threshold: int, among: "BitMap | None" = None,
    ) -> BitMap:
        """All samples of the targeted techs with fewer than ``threshold`` samples
        in ``evidence``, counting only samples of ``among`` when it is given.

        Techs without a BED are never returned.
        """
        failing = BitMap()
        if threshold <= 0:
            return failing
        if among is not None:
            evidence = evidence & among
        for tech_id in self._targeted_capture:
            tech_bm = self._tech_bitmaps.get(str(tech_id), BitMap())
            if len(evidence & tech_bm) < threshold:
                failing |= tech_bm
        return failing

    def _require_quality_data(self, min_quality_evidence: int) -> None:
        if min_quality_evidence > 0 and not self._has_coverage_data:
            raise ValueError(
                "This database was not built with coverage quality data. "
                "Re-create with --min-dp / --min-gq to use --min-quality-evidence."
            )

    def _min_covered(self) -> int:
        """Build-time --min-covered threshold (0 when the database has none)."""
        return self._coverage_filter.get("min_covered", 0) if self._has_coverage_data else 0

    def _drop_uncovered_techs(
        self,
        eligible: BitMap,
        stored: list[tuple],
        min_pass: int,
        min_observed: int,
        min_quality_evidence: int,
    ) -> BitMap:
        """Eligible samples left at a position under ``exclude_no_coverage``.

        A targeted tech that fails any active coverage criterion at the position
        loses all its samples, carriers and failed calls included, as if its BED
        did not cover the position. Dropping only its non-carriers would leave
        carriers with no denominator.

        ``stored`` holds the unpacked bitmaps of every allele stored at the
        position (empty when there is none), so all its alleles share one
        verdict. The query-time criteria count carriers among ``eligible``;
        --min-covered counts them in the whole tech, as it does at build time.
        The verdict is taken on the tech, not on its non-carriers, so it also
        applies when every eligible sample of the tech is a carrier or failed.
        """
        self._require_quality_data(min_quality_evidence)
        pass_bm = BitMap()
        observed_bm = BitMap()
        quality_pass_bm = BitMap()
        for het_bm, hom_bm, fail_bm, _filtered_bm, qp_bm in stored:
            pass_bm |= het_bm | hom_bm
            observed_bm |= het_bm | hom_bm | fail_bm
            if qp_bm is not None:
                quality_pass_bm |= qp_bm
        failing = (
            self._techs_below(pass_bm, min_pass, among=eligible)
            | self._techs_below(observed_bm, min_observed, among=eligible)
            | self._techs_below(quality_pass_bm, min_quality_evidence, among=eligible)
            | self._techs_below(quality_pass_bm, self._min_covered())
        )
        # At a single-allele position N_NO_COVERAGE follows the stored
        # filtered_bitmap, so a tech listed there is dropped too.
        if len(stored) == 1 and stored[0][3]:
            for tech_id in self._targeted_capture:
                tech_bm = self._tech_bitmaps.get(str(tech_id), BitMap())
                if stored[0][3] & tech_bm:
                    failing |= tech_bm
        return eligible - failing

    def _drop_uncovered_techs_by_pos(
        self,
        eligible_by_pos: dict[int, BitMap],
        positions: list[int],
        unpacked_rows: list[tuple],
        min_pass: int,
        min_observed: int,
        min_quality_evidence: int,
    ) -> dict[int, BitMap]:
        """Apply _drop_uncovered_techs to the eligible set of every position.

        ``unpacked_rows`` must hold every allele stored at each position, given
        by ``positions``; a position with no row has no coverage evidence.
        """
        stored: dict[int, list[tuple]] = {}
        for pos, bitmaps in zip(positions, unpacked_rows):
            stored.setdefault(pos, []).append(bitmaps)
        return {
            pos: self._drop_uncovered_techs(
                eligible, stored.get(pos, []),
                min_pass, min_observed, min_quality_evidence,
            ) if eligible else eligible
            for pos, eligible in eligible_by_pos.items()
        }

    def _warn_exclude_no_coverage(self, sf: SampleFilter) -> None:
        """Warn once per call when exclude_no_coverage is set: it biases AF, or
        does nothing because no coverage criterion is active."""
        if not sf.exclude_no_coverage:
            return
        if (sf.min_pass > 0 or sf.min_observed > 0 or sf.min_quality_evidence > 0
                or self._min_covered() > 0):
            msg = (
                "exclude_no_coverage usually biases AF upwards: whether a technology is kept at a "
                "position depends on its carriers there, so the ones dropped are mostly "
                "those with few or no carriers."
            )
        else:
            msg = (
                "exclude_no_coverage has no effect: no coverage criterion is active. Set "
                "min_pass, min_observed or min_quality_evidence, or use a database built "
                "with --min-covered."
            )
        warnings.warn(msg, AfqueryWarning, stacklevel=4)

    def _compute_no_coverage_bm(
        self,
        eligible: BitMap,
        het_bm: BitMap,
        hom_bm: BitMap,
        fail_bm: BitMap,
        min_pass: int,
        min_observed: int,
        filtered_bm: "BitMap | None" = None,
        quality_pass_bm: "BitMap | None" = None,
        min_quality_evidence: int = 0,
        site: "SiteEvidence | None" = None,
    ) -> BitMap:
        """Return bitmap of WES non-carrier samples that should not be assumed hom-ref.

        Phase 1 (query-time): count-based per-tech gate using existing bitmaps.
        Phase 2 (build-time): stored filtered_bitmap + optional quality_pass gate.
        Results are unioned; carriers (het/hom/fail) are never included, nor are
        carriers of any other allele at the position when ``site`` is given.
        """
        self._require_quality_data(min_quality_evidence)
        no_cov = BitMap()
        pass_carriers = het_bm | hom_bm
        all_carriers = het_bm | hom_bm | fail_bm
        # Coverage evidence is a property of the position: a call for any
        # allele there shows it was sequenced, and that sample is not uncovered.
        if site is not None:
            pass_carriers = pass_carriers | site.pass_bm
            all_carriers = all_carriers | site.carrier_bm
            if site.quality_pass_bm is not None:
                quality_pass_bm = site.quality_pass_bm

        # Phase 1: count-based gate
        if min_pass > 0 or min_observed > 0:
            for tech_id in self._targeted_capture:
                tech_bm = self._tech_bitmaps.get(str(tech_id), BitMap())
                tech_eligible = eligible & tech_bm
                if len(tech_eligible) == 0:
                    continue
                pass_count     = len(pass_carriers & tech_eligible)
                observed_count = len(all_carriers & tech_eligible)
                if pass_count < min_pass or observed_count < min_observed:
                    no_cov |= tech_eligible - (all_carriers & tech_eligible)

        # Phase 2: build-time --min-covered. The stored filtered_bitmap counts the
        # carriers of its own allele only and is not updated when samples are
        # removed, so the gate is recomputed from the quality-passing carriers.
        if filtered_bm is not None:
            if site is None or site.quality_pass_bm is None:
                no_cov |= (filtered_bm & eligible) - all_carriers
            if quality_pass_bm is not None:
                failing = self._techs_below(quality_pass_bm, self._min_covered())
                no_cov |= (failing & eligible) - all_carriers

        # Phase 2: quality_pass gate (--min-quality-evidence K)
        if quality_pass_bm is not None and min_quality_evidence > 0:
            for tech_id in self._targeted_capture:
                tech_bm = self._tech_bitmaps.get(str(tech_id), BitMap())
                tech_eligible = eligible & tech_bm
                if len(tech_eligible) == 0:
                    continue
                quality_count = len(quality_pass_bm & tech_eligible)
                if quality_count < min_quality_evidence:
                    no_cov |= tech_eligible - all_carriers

        return no_cov

    def _bitmap_cols(self, with_pos: bool = False) -> list[str]:
        """List of SELECT columns for variant Parquet reads.

        Returns 5 entries for legacy DBs and 7 for Phase 2 DBs.
        """
        cols = (["pos"] if with_pos else []) + [
            "ref", "alt", "het_bitmap", "hom_bitmap", "fail_bitmap",
        ]
        if self._has_coverage_data:
            cols += ["filtered_bitmap", "quality_pass_bitmap"]
        return cols

    def _unpack_bitmaps(
        self, bitmap_cols: tuple,
    ) -> tuple[BitMap, BitMap, BitMap, "BitMap | None", "BitMap | None"]:
        """Deserialize the bitmap suffix of a Parquet row.

        Accepts the trailing 3 cols (legacy) or 5 cols (Phase 2) of a SELECT row.
        Returns: (het, hom, fail, filtered, quality_pass).
        filtered and quality_pass are None for legacy DBs.
        """
        het_bm = deserialize(bytes(bitmap_cols[0]))
        hom_bm = deserialize(bytes(bitmap_cols[1]))
        fail_bm = deserialize(bytes(bitmap_cols[2]))
        if self._has_coverage_data and len(bitmap_cols) >= 5:
            filtered_bm = deserialize(bytes(bitmap_cols[3]))
            quality_pass_bm = deserialize(bytes(bitmap_cols[4]))
        else:
            filtered_bm = None
            quality_pass_bm = None
        return het_bm, hom_bm, fail_bm, filtered_bm, quality_pass_bm

    @staticmethod
    def _site_evidence(unpacked_rows: list[tuple]) -> SiteEvidence:
        """Pool the unpacked bitmaps of every allele stored at one position."""
        pass_bm = BitMap()
        carrier_bm = BitMap()
        site_fail_bm = BitMap()
        quality_pass_bm = None
        carried: list[BitMap] = []
        copies: list[BitMap] = []
        for het_bm, hom_bm, fail_bm, _filtered_bm, qp_bm in unpacked_rows:
            pass_bm |= het_bm | hom_bm
            carrier_bm |= het_bm | hom_bm | fail_bm
            site_fail_bm |= fail_bm
            if qp_bm is not None:
                quality_pass_bm = qp_bm if quality_pass_bm is None else quality_pass_bm | qp_bm
            _add_to_layers(carried, het_bm | hom_bm)
            _add_to_layers(copies, het_bm)
            _add_to_layers(copies, hom_bm)
            _add_to_layers(copies, hom_bm)
        return SiteEvidence(pass_bm, carrier_bm, site_fail_bm, quality_pass_bm,
                            tuple(carried), tuple(copies))

    @classmethod
    def _site_evidence_by_pos(
        cls, positions: list[int], unpacked_rows: list[tuple],
    ) -> dict[int, "SiteEvidence | None"]:
        """Group unpacked rows by position and pool each group.

        Single-allele positions map to None: there is nothing to pool.
        """
        by_pos: dict[int, list[tuple]] = {}
        for pos, bitmaps in zip(positions, unpacked_rows):
            by_pos.setdefault(pos, []).append(bitmaps)
        return {
            pos: cls._site_evidence(group) if len(group) > 1 else None
            for pos, group in by_pos.items()
        }

    def _variant_stats(
        self,
        chrom: str,
        pos: int,
        eligible: BitMap,
        bitmaps: tuple,
        site: "SiteEvidence | None",
        min_pass: int,
        min_observed: int,
        min_quality_evidence: int,
        fail_as_ref: bool = False,
    ) -> VariantStats:
        """Genotype tallies, AC and AN for one allele among the eligible samples.

        ``site`` pools every allele at the position (None when this is the only
        one). A sample with a failed call for any allele at the position has no
        reliable genotype there: it is counted in N_FAIL, shared by every allele
        of the site, and left out of AC. It is also left out of AN unless
        ``fail_as_ref``, which counts it as homozygous reference there.

        Carriers are split by classify_carriers: N_HET and N_HOM_ALT are diploid
        genotypes, N_HEMI the haploid carriers on chrX non-PAR and chrY (males);
        on chrM every carrier is in N_HOM_ALT. Each carrier adds its copies of
        the allele to AC: two for a diploid homozygote, one otherwise.

        Eligible samples carrying only another allele are in none of the
        returned categories, so at a multi-allelic site
        N_HET + N_HOM_ALT + N_HEMI + N_HOM_REF + N_FAIL + N_NO_COVERAGE falls
        short of n_eligible by exactly that number of samples.

        AC_REF is the number of reference alleles at the position among the
        alleles counted in AN, that is, AN minus the AC of every allele stored there,
        whatever its REF, including alleles no eligible sample carries. It is
        the same for every allele of the position, so AN = AC_REF + the sum of
        AC over the alleles of the position. Samples counted in AN without a
        called genotype (N_NO_COVERAGE, and failed calls under ``fail_as_ref``)
        count as reference.
        """
        het_bm, hom_bm, fail_bm, filtered_bm, quality_pass_bm = bitmaps
        site_fail = (site.fail_bm if site is not None else fail_bm) & eligible
        called = eligible - site_fail
        haploid_elig, diploid_elig = split_ploidy(
            eligible, self._male_bm, self._female_bm, chrom, pos, self._genome_build
        )
        het_elig = het_bm & called
        hom_elig = hom_bm & called
        AC = (len((het_elig | hom_elig) & haploid_elig)
              + len(het_elig & diploid_elig)
              + 2 * len(hom_elig & diploid_elig))
        in_AN = eligible if fail_as_ref else called
        AN = len(haploid_elig & in_AN) + 2 * len(diploid_elig & in_AN)
        if site is None:
            site_AC = AC
        else:
            haploid_called = haploid_elig & called
            diploid_called = diploid_elig & called
            site_AC = (sum(len(layer & haploid_called) for layer in site.carried)
                       + sum(len(layer & diploid_called) for layer in site.copies))
        AC_REF = AN - site_AC
        het_cls, hom_cls, hemi_cls = classify_carriers(
            chrom, haploid_elig, diploid_elig, het_elig, hom_elig,
        )
        N_HET = len(het_cls)
        N_HOM_ALT = len(hom_cls)
        N_HEMI = len(hemi_cls)
        N_FAIL = len(site_fail)
        no_cov_bm = self._compute_no_coverage_bm(
            eligible, het_bm, hom_bm, fail_bm,
            min_pass, min_observed,
            filtered_bm=filtered_bm,
            quality_pass_bm=quality_pass_bm,
            min_quality_evidence=min_quality_evidence,
            site=site,
        )
        N_NO_COVERAGE = len(no_cov_bm)
        N_OTHER = 0
        if site is not None:
            N_OTHER = len((site.carrier_bm - (het_bm | hom_bm | site.fail_bm)) & eligible)
        N_HOM_REF = (len(eligible) - N_HET - N_HOM_ALT - N_HEMI
                     - N_FAIL - N_NO_COVERAGE - N_OTHER)
        return VariantStats(AC, AN, N_HET, N_HOM_ALT, N_HEMI, N_HOM_REF, N_FAIL,
                            N_NO_COVERAGE, AC_REF)

    @staticmethod
    def _make_result(
        chrom: str, pos: int, ref: str, alt: str,
        eligible: BitMap, stats: VariantStats,
    ) -> QueryResult:
        return QueryResult(
            variant=VariantKey(chrom=chrom, pos=pos, ref=ref, alt=alt),
            AC=stats.AC, AN=stats.AN, AF=stats.AC / stats.AN if stats.AN > 0 else None,
            n_samples_eligible=len(eligible),
            N_HET=stats.N_HET, N_HOM_ALT=stats.N_HOM_ALT, N_HEMI=stats.N_HEMI,
            N_HOM_REF=stats.N_HOM_REF,
            N_FAIL=stats.N_FAIL, N_NO_COVERAGE=stats.N_NO_COVERAGE,
            AC_REF=stats.AC_REF,
        )

    def _compute_eligible(
        self,
        chrom: str,
        pos: int,
        sample_bitmap: BitMap,
    ) -> BitMap:
        """Return the samples of sample_bitmap that can be genotyped at a position.

        Empty when none can; AN is computed per variant by _variant_stats. Nobody
        can be genotyped in the chrY PARs: PAR loci are counted at their chrX
        coordinates, and split_ploidy gives no allele to anyone there.
        """
        covered = BitMap(self._covered_all_bm)  # start with WGS samples (always covered)
        for capture_idx, paddings, at_least in self._padding_levels:
            if len(paddings) == 1:
                level = 0 if capture_idx.covers(chrom, pos, paddings[0]) else 1
            else:
                level = bisect_left(
                    paddings, True, key=lambda p: capture_idx.covers(chrom, pos, p))
            if level < len(paddings):
                covered |= at_least[level]
        eligible = sample_bitmap & covered

        # A sample with no allele at this position is not eligible at it. The
        # case is chrY in a female: she is neither a carrier nor homozygous
        # reference there, because she has no chrY to genotype. AN has always
        # excluded such samples, so leaving them in the eligible set made
        # N_HOM_REF and n_samples_eligible disagree with it. Every other
        # chromosome is unaffected: on chrX both sexes carry alleles, only the
        # ploidy differs.
        haploid, diploid = split_ploidy(
            eligible, self._male_bm, self._female_bm, chrom, pos, self._genome_build,
        )
        return haploid | diploid

    def _warn_if_chrY_par(self, chrom: str, pos: int) -> bool:
        """Warn, and return True, when a single-position lookup falls in a chrY PAR.

        Nobody is genotyped there, so the lookup returns nothing; the warning
        says why, since the variant may well be in the database at chrX.
        """
        if chrom == "chrY" and is_par(chrom, pos, self._genome_build):
            warnings.warn(
                f"chrY:{pos} lies in a pseudoautosomal region (PAR); PAR variants "
                "are counted at their chrX coordinates, so nobody is genotyped here.",
                AfqueryWarning, stacklevel=4,
            )
            return True
        return False

    def _parquet_path(self, chrom: str, pos: int) -> Path | None:
        """Resolve Parquet path for a point query. Partitioned takes priority over flat."""
        return storage.variant_parquet_for_pos(self._variants_dir, chrom, pos)

    def _parquet_glob(self, chrom: str) -> str | None:
        """Return path/glob pattern for batch/region queries. None if no data for chrom."""
        if chrom in self._glob_cache:
            return self._glob_cache[chrom]
        result = storage.variant_parquet_glob(self._variants_dir, chrom)
        self._glob_cache[chrom] = result
        return result

    # ------------------------------------------------------------------
    # Public query methods
    # ------------------------------------------------------------------

    def query(self, params: QueryParams) -> list[QueryResult]:
        chrom = normalize_chrom(params.chrom)
        pos = params.pos

        if chrom not in self._all_known_chroms:
            warnings.warn(
                f"Chromosome {chrom!r} has no data in this database. "
                f"Available: {sorted(self._all_known_chroms)!r}",
                AfqueryWarning, stacklevel=3,
            )
            return []

        if self._warn_if_chrY_par(chrom, pos):
            return []

        sample_bm = self._build_sample_bitmap(params.filter)
        self._warn_exclude_no_coverage(params.filter)
        eligible = self._compute_eligible(chrom, pos, sample_bm)

        if not eligible:
            return []

        parquet_path = self._parquet_path(chrom, pos)
        if parquet_path is None:
            return []

        cols = ", ".join(self._bitmap_cols(with_pos=False))
        con = storage.connect(temp_directory="/tmp")
        rows = con.execute(
            f"SELECT {cols} FROM read_parquet(?) WHERE pos = ?",
            [str(parquet_path), pos],
        ).fetchall()
        con.close()

        if not rows:
            return []

        sf = params.filter
        unpacked = [(row[0], row[1], self._unpack_bitmaps(row[2:])) for row in rows]
        if sf.exclude_no_coverage:
            eligible = self._drop_uncovered_techs(
                eligible, [bitmaps for _ref, _alt, bitmaps in unpacked],
                sf.min_pass, sf.min_observed, sf.min_quality_evidence,
            )
            if not eligible:
                return []
        site = (self._site_evidence([bitmaps for _ref, _alt, bitmaps in unpacked])
                if len(unpacked) > 1 else None)
        results = []
        for ref, alt, bitmaps in unpacked:
            stats = self._variant_stats(
                chrom, pos, eligible, bitmaps, site,
                sf.min_pass, sf.min_observed, sf.min_quality_evidence, sf.fail_as_ref,
            )
            results.append(self._make_result(chrom, pos, ref, alt, eligible, stats))
        if params.ref is not None:
            results = [r for r in results if r.variant.ref == normalize_allele(params.ref)]
        if params.alt is not None:
            results = [r for r in results if r.variant.alt == normalize_allele(params.alt)]
        return results

    def query_batch(
        self,
        chrom: str,
        variants: list[tuple[int, str, str]],
        sf: SampleFilter,
    ) -> list[QueryResult]:
        """Query multiple variants (pos, ref, alt) in a single Parquet read."""
        chrom = normalize_chrom(chrom)

        if chrom not in self._all_known_chroms:
            warnings.warn(
                f"Chromosome {chrom!r} has no data in this database. "
                f"Available: {sorted(self._all_known_chroms)!r}",
                AfqueryWarning, stacklevel=3,
            )
            return []

        unique_variants = list(dict.fromkeys(
            (pos, normalize_allele(ref), normalize_allele(alt)) for pos, ref, alt in variants
        ))
        sample_bm = self._build_sample_bitmap(sf)
        self._warn_exclude_no_coverage(sf)
        return self._query_batch_inner(
            chrom, unique_variants, sample_bm,
            min_pass=sf.min_pass,
            min_observed=sf.min_observed,
            min_quality_evidence=sf.min_quality_evidence,
            fail_as_ref=sf.fail_as_ref,
            exclude_no_coverage=sf.exclude_no_coverage,
        )

    def query_region_multi(
        self,
        regions: list[tuple[str, int, int]],
        sf: SampleFilter,
    ) -> list[QueryResult]:
        """Query variants across multiple genomic regions (may span chromosomes).

        The sample bitmap is resolved once for all regions.
        Overlapping regions are deduplicated by variant key.
        Results are sorted in genomic order (chr1, chr2, …, chr22, chrX, chrY, chrM).

        Args:
            regions: List of ``(chrom, start, end)`` tuples, 1-based inclusive.
            sf: Sample filter.

        Returns:
            List of :class:`~afquery.models.QueryResult` objects.
        """
        if not regions:
            return []
        sample_bm = self._build_sample_bitmap(sf)
        self._warn_exclude_no_coverage(sf)
        seen: set[tuple[str, int, str, str]] = set()
        results: list[QueryResult] = []
        for chrom, start, end in regions:
            chrom = normalize_chrom(chrom)
            if chrom not in self._all_known_chroms:
                warnings.warn(
                    f"Chromosome {chrom!r} has no data in this database.",
                    AfqueryWarning, stacklevel=3,
                )
                continue
            for r in self._query_region_inner(
                chrom, start, end, sample_bm,
                min_pass=sf.min_pass,
                min_observed=sf.min_observed,
                min_quality_evidence=sf.min_quality_evidence,
                fail_as_ref=sf.fail_as_ref,
                exclude_no_coverage=sf.exclude_no_coverage,
            ):
                key = (r.variant.chrom, r.variant.pos, r.variant.ref, r.variant.alt)
                if key not in seen:
                    seen.add(key)
                    results.append(r)
        results.sort(key=lambda r: (
            CHROM_ORDER.get(r.variant.chrom, len(ALL_CHROMS)),
            r.variant.pos,
            r.variant.alt,
        ))
        return results

    def query_batch_multi(
        self,
        variants: list[tuple[str, int, str, str]],
        sf: SampleFilter,
    ) -> list[QueryResult]:
        """Query variants across multiple chromosomes, preserving input order.

        The sample bitmap is resolved once for all chromosomes.
        Duplicate input variants are deduplicated per chromosome (same as query_batch).

        Args:
            variants: List of ``(chrom, pos, ref, alt)`` tuples.
            sf: Sample filter.

        Returns:
            List of :class:`~afquery.models.QueryResult` objects in input order.
            Variants not found in the database are omitted.
        """
        if not variants:
            return []
        from collections import defaultdict
        sample_bm = self._build_sample_bitmap(sf)
        self._warn_exclude_no_coverage(sf)
        by_chrom: dict[str, list[tuple[int, tuple[int, str, str]]]] = defaultdict(list)
        for idx, (chrom, pos, ref, alt) in enumerate(variants):
            by_chrom[normalize_chrom(chrom)].append(
                (idx, (pos, normalize_allele(ref), normalize_allele(alt))))
        tagged: list[tuple[int, QueryResult]] = []
        for chrom, idx_variants in by_chrom.items():
            if chrom not in self._all_known_chroms:
                warnings.warn(
                    f"Chromosome {chrom!r} has no data in this database.",
                    AfqueryWarning, stacklevel=3,
                )
                continue
            idxs = [i for i, _ in idx_variants]
            per_chrom = [v for _, v in idx_variants]
            unique = list(dict.fromkeys(per_chrom))
            results = self._query_batch_inner(
                chrom, unique, sample_bm,
                min_pass=sf.min_pass,
                min_observed=sf.min_observed,
                min_quality_evidence=sf.min_quality_evidence,
                fail_as_ref=sf.fail_as_ref,
                exclude_no_coverage=sf.exclude_no_coverage,
            )
            # An empty ALT, or REF and ALT, asks for every variant that matches the rest
            result_map: dict[tuple[int, str, str], list[QueryResult]] = defaultdict(list)
            for r in results:
                pos, ref, alt = r.variant.pos, r.variant.ref, r.variant.alt
                for key in {(pos, ref, alt), (pos, ref, ""), (pos, "", "")}:
                    result_map[key].append(r)
            seen_on_chrom: set[tuple[int, str, str]] = set()
            for i, key in zip(idxs, per_chrom):
                for r in result_map.get(key, ()):
                    found = (r.variant.pos, r.variant.ref, r.variant.alt)
                    if found not in seen_on_chrom:
                        seen_on_chrom.add(found)
                        tagged.append((i, r))
        tagged.sort(key=lambda x: x[0])
        return [r for _, r in tagged]

    def _query_region_inner(
        self,
        chrom: str,
        start: int,
        end: int,
        sample_bm: BitMap,
        min_pass: int = 0,
        min_observed: int = 0,
        min_quality_evidence: int = 0,
        fail_as_ref: bool = False,
        exclude_no_coverage: bool = False,
    ) -> list[QueryResult]:
        """Run a region query with a pre-built sample bitmap.

        Caller is responsible for normalization and chrom existence check.
        """
        parquet_glob = self._parquet_glob(chrom)
        if parquet_glob is None:
            return []

        escaped_glob = parquet_glob.replace("'", "''")

        cols = ", ".join(self._bitmap_cols(with_pos=True))
        con = storage.connect(storage.SCAN_THREADS, temp_directory="/tmp")
        rows = con.execute(
            f"SELECT {cols}"
            f" FROM read_parquet('{escaped_glob}') WHERE pos BETWEEN ? AND ?",
            [start, end],
        ).fetchall()
        con.close()

        if not rows:
            return []

        pos_data: dict[int, BitMap] = {}
        for row in rows:
            pos = row[0]
            if pos not in pos_data:
                pos_data[pos] = self._compute_eligible(chrom, pos, sample_bm)

        rows = [row for row in rows if pos_data[row[0]]]
        unpacked = [self._unpack_bitmaps(row[3:]) for row in rows]
        positions = [row[0] for row in rows]
        sites = self._site_evidence_by_pos(positions, unpacked)
        if exclude_no_coverage:
            pos_data = self._drop_uncovered_techs_by_pos(
                pos_data, positions, unpacked,
                min_pass, min_observed, min_quality_evidence,
            )
        results = []
        for row, bitmaps in zip(rows, unpacked):
            pos, ref, alt = row[0], row[1], row[2]
            eligible = pos_data[pos]
            if not eligible:
                continue
            stats = self._variant_stats(
                chrom, pos, eligible, bitmaps, sites[pos],
                min_pass, min_observed, min_quality_evidence, fail_as_ref,
            )
            results.append(self._make_result(chrom, pos, ref, alt, eligible, stats))
        results.sort(key=lambda r: (r.variant.pos, r.variant.alt))
        return results

    def _query_batch_inner(
        self,
        chrom: str,
        unique_variants: list[tuple[int, str, str]],
        sample_bm: BitMap,
        min_pass: int = 0,
        min_observed: int = 0,
        min_quality_evidence: int = 0,
        fail_as_ref: bool = False,
        exclude_no_coverage: bool = False,
    ) -> list[QueryResult]:
        """Run a batch query with a pre-built sample bitmap.

        Caller is responsible for normalization, chrom existence check, and deduplication.
        """
        unique_positions = list(dict.fromkeys(pos for pos, _ref, _alt in unique_variants))

        pos_data: dict[int, BitMap] = {
            pos: self._compute_eligible(chrom, pos, sample_bm) for pos in unique_positions
        }

        valid_positions = [p for p in unique_positions if pos_data[p]]
        if not valid_positions:
            return []

        requested_variants: set[tuple[int, str, str]] = {
            (pos, ref, alt) for pos, ref, alt in unique_variants if pos in set(valid_positions)
        }

        parquet_glob = self._parquet_glob(chrom)
        if parquet_glob is None:
            return []

        escaped_glob = parquet_glob.replace("'", "''")

        col_list = self._bitmap_cols(with_pos=True)
        cols = ", ".join(col_list)
        cols_aliased = ", ".join(f"v.{c}" for c in col_list)

        con = storage.connect(storage.SCAN_THREADS, temp_directory="/tmp")
        if len(valid_positions) < BATCH_IN_THRESHOLD:
            placeholders = ", ".join("?" * len(valid_positions))
            rows = con.execute(
                f"SELECT {cols}"
                f" FROM read_parquet('{escaped_glob}') WHERE pos IN ({placeholders})",
                valid_positions,
            ).fetchall()
        else:
            con.execute("CREATE TEMP TABLE pos_filter (pos UINTEGER)")
            con.executemany("INSERT INTO pos_filter VALUES (?)", [(p,) for p in valid_positions])
            rows = con.execute(
                f"SELECT {cols_aliased}"
                f" FROM read_parquet('{escaped_glob}') v JOIN pos_filter pf ON v.pos = pf.pos"
            ).fetchall()
        con.close()

        # Pooled before the request filter: an allele nobody asked for still
        # has carriers who must not be counted as hom-ref for the others.
        unpacked = [self._unpack_bitmaps(row[3:]) for row in rows]
        positions = [row[0] for row in rows]
        sites = self._site_evidence_by_pos(positions, unpacked)
        if exclude_no_coverage:
            pos_data = self._drop_uncovered_techs_by_pos(
                pos_data, positions, unpacked,
                min_pass, min_observed, min_quality_evidence,
            )
        results = []
        for row, bitmaps in zip(rows, unpacked):
            pos, ref, alt = row[0], row[1], row[2]
            if requested_variants.isdisjoint(((pos, ref, alt), (pos, ref, ""), (pos, "", ""))):
                continue
            eligible = pos_data[pos]
            if not eligible:
                continue
            stats = self._variant_stats(
                chrom, pos, eligible, bitmaps, sites[pos],
                min_pass, min_observed, min_quality_evidence, fail_as_ref,
            )
            results.append(self._make_result(chrom, pos, ref, alt, eligible, stats))
        results.sort(key=lambda r: (r.variant.pos, r.variant.alt))
        return results

    def query_region(
        self,
        chrom: str,
        start: int,
        end: int,
        sf: SampleFilter,
    ) -> list[QueryResult]:
        """Query all variants in a 1-based inclusive range [start, end]."""
        chrom = normalize_chrom(chrom)

        if chrom not in self._all_known_chroms:
            warnings.warn(
                f"Chromosome {chrom!r} has no data in this database. "
                f"Available: {sorted(self._all_known_chroms)!r}",
                AfqueryWarning, stacklevel=3,
            )
            return []

        sample_bm = self._build_sample_bitmap(sf)
        self._warn_exclude_no_coverage(sf)
        return self._query_region_inner(
            chrom, start, end, sample_bm,
            min_pass=sf.min_pass,
            min_observed=sf.min_observed,
            min_quality_evidence=sf.min_quality_evidence,
            fail_as_ref=sf.fail_as_ref,
            exclude_no_coverage=sf.exclude_no_coverage,
        )

    def variant_info(self, params: QueryParams) -> list[SampleCarrier]:
        """Return all samples carrying the variant at params.chrom:params.pos.

        Each returned :class:`~afquery.models.SampleCarrier` includes the
        sample's name, sex, technology, phenotype codes, genotype and FILTER
        status. The genotype labels are the classes counted by query():
        ``het``, ``hom`` and ``hemi`` for N_HET, N_HOM_ALT and N_HEMI, ``alt``
        for N_FAIL and ``no_coverage`` for N_NO_COVERAGE.

        ``exclude_no_coverage`` is ignored here: the carriers of a technology
        that query() would drop are still listed with their genotype, next to
        its non-carriers labelled ``no_coverage``.

        Args:
            params: Query parameters (chrom, pos, optional ref/alt, sample filter).

        Returns:
            List of :class:`~afquery.models.SampleCarrier`, sorted by
            ``sample_id``.  Empty if the variant is absent or no eligible
            carrier exists.
        """
        chrom = normalize_chrom(params.chrom)
        pos = params.pos

        if chrom not in self._all_known_chroms:
            warnings.warn(
                f"Chromosome {chrom!r} has no data in this database. "
                f"Available: {sorted(self._all_known_chroms)!r}",
                AfqueryWarning, stacklevel=3,
            )
            return []

        if self._warn_if_chrY_par(chrom, pos):
            return []

        sample_bm = self._build_sample_bitmap(params.filter)
        parquet_path = self._parquet_path(chrom, pos)
        if parquet_path is None:
            return []

        cols = ", ".join(self._bitmap_cols(with_pos=True))
        con = storage.connect(temp_directory="/tmp")
        rows = con.execute(
            f"SELECT {cols}"
            " FROM read_parquet(?) WHERE pos = ?",
            [str(parquet_path), pos],
        ).fetchall()
        con.close()

        if not rows:
            return []

        site = (self._site_evidence([self._unpack_bitmaps(r[3:]) for r in rows])
                if len(rows) > 1 else None)
        if params.ref is not None:
            rows = [r for r in rows if r[1] == normalize_allele(params.ref)]
        if params.alt is not None:
            rows = [r for r in rows if r[2] == normalize_allele(params.alt)]
        if not rows:
            return []

        # Warn if multiple alleles found without explicit ref/alt filter
        if len(rows) > 1 and params.ref is None and params.alt is None:
            alts = ", ".join(r[2] for r in rows)
            warnings.warn(
                f"Multiple alleles found at {chrom}:{pos} ({alts}). "
                "Use --ref/--alt to restrict to a specific variant.",
                AfqueryWarning, stacklevel=3,
            )

        # Same eligible set as query(): a call outside the sample's capture
        # region is not counted there, so it is not listed here either.
        eligible = self._compute_eligible(chrom, pos, sample_bm)
        haploid, diploid = split_ploidy(
            eligible, self._male_bm, self._female_bm, chrom, pos, self._genome_build,
        )
        sf = params.filter

        carriers: list[SampleCarrier] = []
        for row in rows:
            row_pos, ref, alt = row[0], row[1], row[2]
            het_bm, hom_bm, fail_bm, filtered_bm, quality_pass_bm = self._unpack_bitmaps(row[3:])
            # As in _variant_stats, a failed call for any allele at the position
            # makes the sample's genotype there unknown, for every allele.
            fail_elig = (site.fail_bm if site is not None else fail_bm) & eligible
            het_elig = (het_bm & eligible) - fail_elig
            hom_elig = (hom_bm & eligible) - fail_elig
            no_cov_bm = self._compute_no_coverage_bm(
                eligible, het_bm, hom_bm, fail_bm,
                sf.min_pass, sf.min_observed,
                filtered_bm=filtered_bm,
                quality_pass_bm=quality_pass_bm,
                min_quality_evidence=sf.min_quality_evidence,
                site=site,
            )
            no_cov_elig = no_cov_bm & eligible
            het_cls, hom_cls, hemi_cls = classify_carriers(
                chrom, haploid, diploid, het_elig, hom_elig,
            )

            seen: set[int] = set()
            for label, cls in (("hom", hom_cls), ("het", het_cls), ("hemi", hemi_cls)):
                for sid in sorted(cls):
                    if sid not in seen:
                        seen.add(sid)
                        carriers.append(self._make_carrier(sid, label, True))
            for sid in sorted(fail_elig):
                seen.add(sid)
                carriers.append(self._make_carrier(sid, "alt", False))
            for sid in sorted(no_cov_elig):
                if sid not in seen:
                    seen.add(sid)
                    carriers.append(self._make_carrier(sid, "no_coverage", None))

        carriers.sort(key=lambda c: c.sample_id)
        return carriers

    def _make_carrier(
        self,
        sample_id: int,
        genotype: str,
        filter_pass: bool | None,
    ) -> SampleCarrier:
        s = self._samples_by_id[sample_id]
        tech_name = self._tech_map[s.tech_id].tech_name
        phenotypes = self._sample_phenotypes.get(sample_id, [])
        return SampleCarrier(
            sample_id=sample_id,
            sample_name=s.sample_name,
            sex=s.sex,
            tech_name=tech_name,
            phenotypes=sorted(phenotypes),
            genotype=genotype,
            filter_pass=filter_pass,
        )
