"""Evidence accounting, calibration profiles, sensitivity sweeps, and reporting."""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from hashlib import sha256
from typing import Literal

import numpy as np

from .model import HYPOTHESES, FactoredModel, credible_interval, factored_model
from .validate import LAYOUTS, ValidatedPhaseInput, validate_review_input

STUDY40_REFERENCE_COMMIT = "c1caf83"
EMPIRICAL_COVERAGE_NOTE = (
    "Nominal 90% model interval; Study 40 empirical coverage was 75.9-89.9% under linkage."
)

# Frozen Study 40 calibration table from 40_boundary_phase/outputs/calibration_params.tsv
# (and CALIBRATION.md). Never silently applied as the default review profile.
STUDY40_CALIBRATION_PARAMS: dict[str, dict[str, float]] = {
    "PDS": dict(tau=0.5, rho_z=0.04, rho_phi=0.04, theta_conf=0.55, theta_tv=0.05),
    "PSS": dict(tau=0.6, rho_z=0.08, rho_phi=0.08, theta_conf=0.55, theta_tv=0.05),
    "PDDS": dict(tau=0.5, rho_z=0.04, rho_phi=0.04, theta_conf=0.55, theta_tv=0.05),
    "PPS": dict(tau=0.5, rho_z=0.04, rho_phi=0.04, theta_conf=0.55, theta_tv=0.05),
}


def hashed_positions(bp: np.ndarray) -> np.ndarray:
    """Deterministic Study 38/40 32-bit Murmur3-style position hash."""
    x = np.asarray(bp, dtype=np.uint64)
    x = ((x ^ (x >> np.uint64(16))) * np.uint64(0x7FEB352D)) & np.uint64(0xFFFFFFFF)
    x = ((x ^ (x >> np.uint64(15))) * np.uint64(0x846CA68B)) & np.uint64(0xFFFFFFFF)
    return x ^ (x >> np.uint64(16))


def thin_marker_indices(
    indices: np.ndarray,
    bp: np.ndarray,
    cm: np.ndarray,
    tv: np.ndarray,
    step_cm: float,
    *,
    hash_buckets: tuple[int, ...] | None = None,
) -> np.ndarray:
    """Deterministic per-substitution-class hash-bin thinning at `step_cm`."""
    idx = np.asarray(indices, dtype=np.intp)
    if len(idx) == 0:
        return idx.copy()
    key = hashed_positions(bp[idx])
    if hash_buckets is not None:
        keep_b = np.isin((key % np.uint64(5)).astype(np.int64), hash_buckets)
        idx = idx[keep_b]
        key = key[keep_b]
        if len(idx) == 0:
            return idx
    order = np.argsort(key, kind="stable")
    pool = idx[order]
    q = np.floor(cm[pool] / float(step_cm)).astype(np.int64) * 2 + tv[pool].astype(np.int64)
    _, first = np.unique(q, return_index=True)
    return np.sort(pool[first])


def _indices_digest(indices: np.ndarray) -> str:
    return sha256(np.asarray(indices, dtype="<i8").tobytes()).hexdigest()


def _max_gap(pos_cm: np.ndarray, lo: float, hi: float) -> tuple[float | None, float | None, float | None]:
    if len(pos_cm) == 0:
        return None, None, None
    edges = np.r_[lo, pos_cm, hi]
    widths = np.diff(edges)
    j = int(np.argmax(widths))
    return float(widths[j]), float(edges[j]), float(edges[j + 1])


@dataclass(frozen=True)
class PhaseReviewConfig:
    """Configuration for experimental local boundary vs. phase-switch review.

    The default profile is explicitly uncalibrated (`calibrated=False`), runs on
    unthinned primary markers (`thinning_cm=None`), uses equal 5-class priors,
    and runs pooled/`ts`/`tv` views plus thinning and error sensitivity sweeps.
    Use `study40_replay_config(layout)` for exact Study 40 parameter replay.
    """

    tau: float = 1.0
    rho_z: float = 0.04
    rho_phi: float = 0.04
    error: float = 0.01
    class_priors: tuple[float, float, float, float, float] = (0.2, 0.2, 0.2, 0.2, 0.2)
    bin_cm: float = 0.125
    min_bins: int = 16
    min_ref_alleles: int = 14
    theta_conf: float = 0.70
    theta_tv: float = 0.10
    side_conf: float = 0.80
    ordering_conf: float = 0.80
    min_orientable_prob: float = 0.50
    allele_min_common: float = 0.80
    allele_min_orientable: float = 0.80
    allele_min_orientation: float = 0.90
    thinning_cm: float | None = None
    hash_buckets: tuple[int, ...] | None = None
    thin_before_joint: bool = False
    span_mode: Literal["window", "observed_window_markers"] = "window"
    run_sensitivity: bool = True
    thinning_sensitivity_cm: tuple[float, ...] = (0.01, 0.05, 0.10)
    error_sensitivity: tuple[float, ...] = (0.005, 0.01, 0.02, 0.05)
    calibrated: bool = False
    profile_name: str = "default_uncalibrated"
    calibration_source: str | None = None

    def __post_init__(self) -> None:
        if not (np.isfinite(self.tau) and self.tau > 0.0):
            raise ValueError(f"tau must be finite and > 0, got {self.tau}")
        if not (np.isfinite(self.rho_z) and self.rho_z >= 0.0):
            raise ValueError(f"rho_z must be finite and >= 0, got {self.rho_z}")
        if not (np.isfinite(self.rho_phi) and self.rho_phi >= 0.0):
            raise ValueError(f"rho_phi must be finite and >= 0, got {self.rho_phi}")
        if not (np.isfinite(self.error) and 0.0 < self.error < 0.5):
            raise ValueError(f"error must satisfy 0 < error < 0.5, got {self.error}")
        if len(self.class_priors) != 5 or any(not np.isfinite(p) or p <= 0.0 for p in self.class_priors):
            raise ValueError("class_priors must contain 5 strictly positive finite numbers")
        if not (np.isfinite(self.bin_cm) and self.bin_cm > 0.0):
            raise ValueError(f"bin_cm must be finite and > 0, got {self.bin_cm}")
        if isinstance(self.min_bins, bool) or self.min_bins < 2:
            raise ValueError(f"min_bins must be an integer >= 2, got {self.min_bins}")
        if isinstance(self.min_ref_alleles, bool) or self.min_ref_alleles < 1:
            raise ValueError(f"min_ref_alleles must be an integer >= 1, got {self.min_ref_alleles}")
        for name in (
            "theta_conf",
            "theta_tv",
            "side_conf",
            "ordering_conf",
            "min_orientable_prob",
            "allele_min_common",
            "allele_min_orientable",
            "allele_min_orientation",
        ):
            val = getattr(self, name)
            if not (np.isfinite(val) and 0.0 < val <= 1.0):
                raise ValueError(f"{name} must be in (0, 1], got {val}")
        if self.thinning_cm is not None and not (np.isfinite(self.thinning_cm) and self.thinning_cm > 0.0):
            raise ValueError(f"thinning_cm must be None or finite > 0, got {self.thinning_cm}")
        if self.hash_buckets is not None:
            if not self.hash_buckets or any(b not in (0, 1, 2, 3, 4) for b in self.hash_buckets):
                raise ValueError(f"hash_buckets must be a nonempty subset of (0,1,2,3,4), got {self.hash_buckets}")
        if self.span_mode not in ("window", "observed_window_markers"):
            raise ValueError(f"span_mode must be 'window' or 'observed_window_markers', got {self.span_mode!r}")
        for step in self.thinning_sensitivity_cm:
            if not (np.isfinite(step) and step > 0.0):
                raise ValueError(f"thinning_sensitivity_cm entries must be > 0, got {step}")
        for err in self.error_sensitivity:
            if not (np.isfinite(err) and 0.0 < err < 0.5):
                raise ValueError(f"error_sensitivity entries must lie in (0, 0.5), got {err}")


def study40_replay_config(
    layout: str,
    *,
    mode: Literal["challenge", "simulation"] = "challenge",
    run_sensitivity: bool = True,
) -> PhaseReviewConfig:
    """Return a frozen Study 40 replay profile for one of the four layouts.

    Parameters match Study 40 (`c1caf83`, `outputs/calibration_params.tsv` and
    `CALIBRATION.md`):
      - `mode="challenge"`: complete sites inside window first, then `0.01 cM`
        per-class hash-bin thinning across all buckets and observed marker span.
      - `mode="simulation"`: hash buckets `(3, 4)` thinned at `0.01 cM` prior
        to joint missingness filtering on the supplied window span.
    """
    if layout not in LAYOUTS:
        raise ValueError(f"layout must be one of {LAYOUTS}, got {layout!r}")
    if mode not in ("challenge", "simulation"):
        raise ValueError(f"mode must be 'challenge' or 'simulation', got {mode!r}")
    p = STUDY40_CALIBRATION_PARAMS[layout]
    return PhaseReviewConfig(
        tau=p["tau"],
        rho_z=p["rho_z"],
        rho_phi=p["rho_phi"],
        error=0.01,
        class_priors=(0.2, 0.2, 0.2, 0.2, 0.2),
        bin_cm=0.125,
        min_bins=16,
        min_ref_alleles=14,
        theta_conf=p["theta_conf"],
        theta_tv=p["theta_tv"],
        thinning_cm=0.01,
        hash_buckets=(3, 4) if mode == "simulation" else None,
        thin_before_joint=(mode == "simulation"),
        span_mode="window" if mode == "simulation" else "observed_window_markers",
        run_sensitivity=run_sensitivity,
        calibrated=True,
        profile_name=f"study40_replay_{layout}_{mode}",
        calibration_source=(
            f"Study 40 (commit {STUDY40_REFERENCE_COMMIT}; frozen 1000G JPT/TSI calibration, "
            "not externally recalibrated for arbitrary cohorts)"
        ),
    )


@dataclass(frozen=True)
class LocationEstimate:
    """Cutpoint location summary with explicit open-flank and coverage metadata."""

    estimate_type: str
    calibrated: bool
    empirical_coverage_note: str
    map_cm: float | None
    mean_cm: float | None
    ci_lo_cm: float | None
    ci_hi_cm: float | None
    ci_width_cm: float | None
    raw_ci_lo_cm: float | None
    raw_ci_hi_cm: float | None
    open_left: bool
    open_right: bool
    left_flank_mass: float
    right_flank_mass: float


@dataclass(frozen=True)
class OrientationTrack:
    """Per-bin sharing, orientability, and focal copy (P0 col 0) orientation."""

    bin_edges_cm: tuple[float, ...]
    bin_centers_cm: tuple[float, ...]
    bin_common: np.ndarray
    bin_orientable: np.ndarray
    bin_col0: np.ndarray
    bin_col0_conditional: np.ndarray
    min_orientable_prob: float


@dataclass(frozen=True)
class ModelViewSummary:
    """Posterior summaries for a single model (`sumprod` or `fhmm`) on one marker view."""

    model_name: str
    post: dict[str, float]
    lls: dict[str, float] | None
    map_class: str
    map_prob: float
    full_margin: float
    boundary_location: LocationEstimate | None
    boundary_bound_location: LocationEstimate | None
    boundary_comb_location: LocationEstimate | None
    switch_location: LocationEstimate | None
    switch_phase_location: LocationEstimate | None
    switch_comb_location: LocationEstimate | None
    switch_locations_by_person: dict[str, LocationEstimate] | None
    exp_boundaries: float | None
    exp_switches_total: float | None
    exp_switches_p0: float | None
    exp_switches_by_person: dict[str, float] | None
    p_left_bound: float | None
    p_left_comb: float | None
    p_left_any: float | None
    ord_comb: dict[str, float] | None
    nonshared_phased_dropout_prob: float | None
    nonshared_unorientable_prob: float | None
    nonshared_opposite_bridge_prob: float | None
    orientation: OrientationTrack | None


@dataclass(frozen=True)
class CoverageAudit:
    """Window marker counts, per-person missingness, flanks, gaps, and selection digests."""

    window_chrom: int
    window_start_cm: float
    window_end_cm: float
    fit_start_cm: float
    fit_end_cm: float
    fit_span_cm: float
    n_bins: int
    window_markers_total: int
    holdout_markers_in_window: int
    ref_filtered_in_window: int
    joint_observed_pre_thin: int
    used_total: int
    used_ts: int
    used_tv: int
    half_counts_ts: tuple[int, int]
    half_counts_tv: tuple[int, int]
    eligible: bool
    per_person_observed: dict[str, int]
    per_person_missing_rate: dict[str, float]
    first_used_cm: float | None
    last_used_cm: float | None
    left_empty_flank_cm: float
    right_empty_flank_cm: float
    max_gap_cm: float | None
    max_gap_start_cm: float | None
    max_gap_end_cm: float | None
    max_gap_ts_cm: float | None
    max_gap_tv_cm: float | None
    selected_indices_sha256: str
    selected_ts_indices_sha256: str
    selected_tv_indices_sha256: str


@dataclass(frozen=True)
class SensitivityEntry:
    """Single thinning or genotyping-error sensitivity perturbation summary."""

    axis: str
    value: float
    used_ts: int
    used_tv: int
    eligible: bool
    event_label: str
    sumprod_map: str
    sumprod_map_prob: float
    fhmm_map: str
    fhmm_map_prob: float
    boundary_map_cm: float | None
    switch_map_cm: float | None


@dataclass(frozen=True)
class HeldOutAlleleReview:
    """Held-out focal site allele review without refitting on partner calls."""

    site_index: int
    bp: int
    cm: float
    tv: bool
    bin_index: int
    p0_heterozygous: bool
    p0_alleles: tuple[int, int] | None
    sp_common: float | None
    sp_orientable: float | None
    sp_col0: float | None
    fh_common: float | None
    fh_orientable: float | None
    fh_col0: float | None
    selected_col: int | None
    selected_allele: int | None
    p_allele1_sp: float | None
    p_allele1_fh: float | None
    status: str


@dataclass(frozen=True)
class PhaseReviewResult:
    """Structured review-only output separating event, side, ordering, location, and orientation."""

    status: str
    review_only: bool
    calibrated: bool
    profile_name: str
    calibration_source: str | None
    layout: str
    people: tuple[str, ...]
    phased_people: tuple[str, ...]
    window: tuple[int, float, float]
    phase_blocks_verified: bool
    event_label: str
    event_reason: str
    shared_side: str
    p_left_shared: float | None
    event_ordering: str
    ordering_probs: dict[str, float] | None
    boundary_location: LocationEstimate | None
    switch_location: LocationEstimate | None
    orientation_sumprod: OrientationTrack | None
    orientation_fhmm: OrientationTrack | None
    sumprod_pooled: ModelViewSummary | None
    sumprod_ts: ModelViewSummary | None
    sumprod_tv: ModelViewSummary | None
    fhmm_pooled: ModelViewSummary | None
    fhmm_ts: ModelViewSummary | None
    fhmm_tv: ModelViewSummary | None
    flags: tuple[str, ...]
    warnings: tuple[str, ...]
    sensitivity: tuple[SensitivityEntry, ...]
    holdout_alleles: tuple[HeldOutAlleleReview, ...]
    coverage: CoverageAudit
    config: PhaseReviewConfig
    provenance: dict[str, object]


def _build_location(
    probs: np.ndarray,
    edges_rel_cm: np.ndarray,
    fit_start_cm: float,
    n_bins: int,
    first_used_bin: int | None,
    last_used_bin: int | None,
    calibrated: bool,
) -> LocationEstimate:
    K = n_bins - 1
    p = np.asarray(probs, dtype=np.float64)
    total = float(p.sum())
    if total <= 0.0 or not np.isfinite(total) or first_used_bin is None or last_used_bin is None:
        return LocationEstimate(
            estimate_type="model_estimate",
            calibrated=calibrated,
            empirical_coverage_note=EMPIRICAL_COVERAGE_NOTE,
            map_cm=None,
            mean_cm=None,
            ci_lo_cm=None,
            ci_hi_cm=None,
            ci_width_cm=None,
            raw_ci_lo_cm=None,
            raw_ci_hi_cm=None,
            open_left=True,
            open_right=True,
            left_flank_mass=0.0,
            right_flank_mass=0.0,
        )

    p_norm = p / total
    ci = credible_interval(p_norm, edges_rel_cm, level=0.90)
    lo_idx = int(ci["lo_idx"])
    hi_idx = int(ci["hi_idx"])
    raw_lo = fit_start_cm + float(ci["ci_lo"])
    raw_hi = fit_start_cm + float(ci["ci_hi"])

    left_mass = float(p_norm[:first_used_bin].sum()) if first_used_bin > 0 else 0.0
    right_mass = float(p_norm[last_used_bin:].sum()) if last_used_bin < n_bins - 1 else 0.0

    open_left = bool(lo_idx == 0 or (first_used_bin > 0 and (lo_idx <= first_used_bin or left_mass >= 0.05)))
    open_right = bool(
        hi_idx == K - 1 or (last_used_bin < n_bins - 1 and (hi_idx >= last_used_bin - 1 or right_mass >= 0.05))
    )

    ci_lo = None if open_left else raw_lo
    ci_hi = None if open_right else raw_hi
    ci_width = None if (open_left or open_right) else float(raw_hi - raw_lo)

    return LocationEstimate(
        estimate_type="model_estimate",
        calibrated=calibrated,
        empirical_coverage_note=EMPIRICAL_COVERAGE_NOTE,
        map_cm=fit_start_cm + float(ci["map_cm"]),
        mean_cm=fit_start_cm + float(ci["mean_cm"]),
        ci_lo_cm=ci_lo,
        ci_hi_cm=ci_hi,
        ci_width_cm=ci_width,
        raw_ci_lo_cm=raw_lo,
        raw_ci_hi_cm=raw_hi,
        open_left=open_left,
        open_right=open_right,
        left_flank_mass=left_mass,
        right_flank_mass=right_mass,
    )


def _raw_intervals_overlap(a: LocationEstimate | None, b: LocationEstimate | None) -> bool:
    if a is None or b is None:
        return False
    if a.raw_ci_lo_cm is None or a.raw_ci_hi_cm is None or b.raw_ci_lo_cm is None or b.raw_ci_hi_cm is None:
        return True
    return a.raw_ci_lo_cm <= b.raw_ci_hi_cm + 1e-9 and b.raw_ci_lo_cm <= a.raw_ci_hi_cm + 1e-9


def _make_orientation_track(
    fit_start_cm: float,
    fit_span_cm: float,
    n_bins: int,
    bin_common: np.ndarray,
    bin_orientable: np.ndarray,
    bin_col0: np.ndarray,
    bin_col0_cond: np.ndarray,
    min_orientable_prob: float,
) -> OrientationTrack:
    edges = fit_start_cm + (np.arange(n_bins + 1, dtype=np.float64) / n_bins) * fit_span_cm
    centers = 0.5 * (edges[:-1] + edges[1:])
    bc = np.array(bin_common, dtype=np.float64, copy=True)
    bo = np.array(bin_orientable, dtype=np.float64, copy=True)
    b0 = np.array(bin_col0, dtype=np.float64, copy=True)
    b0c = np.array(bin_col0_cond, dtype=np.float64, copy=True)
    for arr in (bc, bo, b0, b0c):
        arr.setflags(write=False)
    return OrientationTrack(
        bin_edges_cm=tuple(float(v) for v in edges),
        bin_centers_cm=tuple(float(v) for v in centers),
        bin_common=bc,
        bin_orientable=bo,
        bin_col0=b0,
        bin_col0_conditional=b0c,
        min_orientable_prob=float(min_orientable_prob),
    )


def _classify_event_label(
    post_all: Mapping[str, float],
    post_ts: Mapping[str, float],
    post_tv: Mapping[str, float],
    eligible: bool,
    theta_conf: float,
    theta_tv: float,
) -> tuple[str, str]:
    """Conservative 5-class classification requiring pooled, ts, and tv support."""
    if not eligible:
        return "unresolved", "insufficient_class_or_half_window_coverage"
    best = max(HYPOTHESES, key=lambda k: post_all[k])
    if post_all[best] < theta_conf:
        return "unresolved", "pooled_posterior_below_threshold"
    if best == "combined" and post_all["combined"] <= max(post_all["genuine_boundary"], post_all["phase_error"]):
        return "unresolved", "combined_not_leading_single_events"
    if post_ts[best] < theta_tv or post_tv[best] < theta_tv:
        return "unresolved", "ts_tv_disagreement"
    return best, "cleared_pooled_ts_tv_thresholds"


def _select_fitting_indices(
    validated: ValidatedPhaseInput,
    min_ref_alleles: int,
    thinning_cm: float | None,
    hash_buckets: tuple[int, ...] | None,
    thin_before_joint: bool,
) -> tuple[np.ndarray, int, int]:
    """Return `(selected_indices, ref_filtered_count, joint_observed_pre_thin_count)`.

    Holdout sites are excluded BEFORE thinning and BEFORE joint filtering.
    """
    win_non_holdout = validated.window_mask & (~validated.holdout_mask)
    ref_ok = (validated.ones + validated.zeros) >= min_ref_alleles
    ref_filtered = int(np.sum(win_non_holdout & (~ref_ok)))

    candidate_mask = win_non_holdout & ref_ok
    joint_ok = (validated.y >= 0).all(axis=1)
    joint_pre_thin = int(np.sum(candidate_mask & joint_ok))

    if thin_before_joint:
        pool = np.flatnonzero(candidate_mask)
        if thinning_cm is not None:
            pool = thin_marker_indices(
                pool, validated.bp, validated.cm, validated.tv, thinning_cm, hash_buckets=hash_buckets
            )
        elif hash_buckets is not None:
            key = hashed_positions(validated.bp[pool])
            pool = pool[np.isin((key % np.uint64(5)).astype(np.int64), hash_buckets)]
        selected = pool[joint_ok[pool]]
    else:
        pool = np.flatnonzero(candidate_mask & joint_ok)
        if thinning_cm is not None:
            selected = thin_marker_indices(
                pool, validated.bp, validated.cm, validated.tv, thinning_cm, hash_buckets=hash_buckets
            )
        elif hash_buckets is not None:
            key = hashed_positions(validated.bp[pool])
            selected = pool[np.isin((key % np.uint64(5)).astype(np.int64), hash_buckets)]
        else:
            selected = pool

    return selected, ref_filtered, joint_pre_thin


def _fit_grid_geometry(
    validated: ValidatedPhaseInput,
    config: PhaseReviewConfig,
) -> tuple[float, float, float, int]:
    _, win_start, win_end = validated.window
    if config.span_mode == "observed_window_markers":
        win_idx = np.flatnonzero(validated.window_mask & (~validated.holdout_mask))
        if len(win_idx) >= 2:
            cm0 = float(validated.cm[win_idx[0]])
            cm1 = float(validated.cm[win_idx[-1]])
            if cm1 > cm0:
                span = cm1 - cm0
                n_bins = max(config.min_bins, int(round(span / config.bin_cm)))
                return cm0, cm1, span, n_bins
    span = win_end - win_start
    n_bins = max(config.min_bins, int(round(span / config.bin_cm)))
    return win_start, win_end, span, n_bins


def _summarize_sumprod(
    raw: dict[str, object],
    fit_start_cm: float,
    fit_span_cm: float,
    n_bins: int,
    first_bin: int | None,
    last_bin: int | None,
    config: PhaseReviewConfig,
    include_orientation: bool,
) -> ModelViewSummary:
    edges_rel = (np.arange(1, n_bins, dtype=np.float64) / n_bins) * fit_span_cm
    b_any = _build_location(raw["p_b_any"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    b_bound = _build_location(raw["p_b_bound"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    b_comb = _build_location(raw["p_b_comb"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    s_any = _build_location(raw["p_s_any"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    s_phase = _build_location(raw["p_s_phase"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    s_comb = _build_location(raw["p_s_comb"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]

    track = None
    if include_orientation and "bin_orientable" in raw:
        track = _make_orientation_track(
            fit_start_cm,
            fit_span_cm,
            n_bins,
            raw["bin_common"],  # type: ignore[arg-type]
            raw["bin_orientable"],  # type: ignore[arg-type]
            raw["bin_col0"],  # type: ignore[arg-type]
            raw["bin_col0_conditional"],  # type: ignore[arg-type]
            config.min_orientable_prob,
        )

    return ModelViewSummary(
        model_name="sumprod",
        post=dict(raw["post"]),  # type: ignore[arg-type]
        lls=dict(raw["lls"]),  # type: ignore[arg-type]
        map_class=str(raw["map_class"]),
        map_prob=float(raw["map_prob"]),  # type: ignore[arg-type]
        full_margin=float(raw["full_margin"]),  # type: ignore[arg-type]
        boundary_location=b_any,
        boundary_bound_location=b_bound,
        boundary_comb_location=b_comb,
        switch_location=s_any,
        switch_phase_location=s_phase,
        switch_comb_location=s_comb,
        switch_locations_by_person=None,
        exp_boundaries=None,
        exp_switches_total=None,
        exp_switches_p0=None,
        exp_switches_by_person=None,
        p_left_bound=float(raw["p_left_bound"]),  # type: ignore[arg-type]
        p_left_comb=float(raw["p_left_comb"]),  # type: ignore[arg-type]
        p_left_any=float(raw["p_left_any"]),  # type: ignore[arg-type]
        ord_comb=dict(raw["ord_comb"]),  # type: ignore[arg-type]
        nonshared_phased_dropout_prob=float(raw["nonshared_phased_dropout_prob"]),  # type: ignore[arg-type]
        nonshared_unorientable_prob=float(raw["nonshared_unorientable_prob"]),  # type: ignore[arg-type]
        nonshared_opposite_bridge_prob=float(raw["nonshared_opposite_bridge_prob"]),  # type: ignore[arg-type]
        orientation=track,
    )


def _summarize_fhmm(
    raw: dict[str, object],
    phased_people: tuple[str, ...],
    fit_start_cm: float,
    fit_span_cm: float,
    n_bins: int,
    first_bin: int | None,
    last_bin: int | None,
    config: PhaseReviewConfig,
    include_orientation: bool,
) -> ModelViewSummary:
    edges_rel = (np.arange(1, n_bins, dtype=np.float64) / n_bins) * fit_span_cm
    b_any = _build_location(raw["p_b_cut"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    s_any = _build_location(raw["p_s_cut_any"], edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)  # type: ignore[arg-type]
    p_s_by_person: tuple[np.ndarray, ...] = raw["p_s_cut_by_person"]  # type: ignore[assignment]
    exp_by_person: tuple[float, ...] = raw["exp_switches_by_person"]  # type: ignore[assignment]

    switch_locs = {
        name: _build_location(p_vec, edges_rel, fit_start_cm, n_bins, first_bin, last_bin, config.calibrated)
        for name, p_vec in zip(phased_people, p_s_by_person)
    }
    exp_map = {name: float(val) for name, val in zip(phased_people, exp_by_person)}

    track = None
    if include_orientation:
        track = _make_orientation_track(
            fit_start_cm,
            fit_span_cm,
            n_bins,
            raw["bin_common"],  # type: ignore[arg-type]
            raw["bin_orientable"],  # type: ignore[arg-type]
            raw["bin_col0"],  # type: ignore[arg-type]
            raw["bin_col0_conditional"],  # type: ignore[arg-type]
            config.min_orientable_prob,
        )

    return ModelViewSummary(
        model_name="fhmm",
        post=dict(raw["post"]),  # type: ignore[arg-type]
        lls=None,
        map_class=str(raw["map_class"]),
        map_prob=float(raw["map_prob"]),  # type: ignore[arg-type]
        full_margin=float(raw["full_margin"]),  # type: ignore[arg-type]
        boundary_location=b_any,
        boundary_bound_location=None,
        boundary_comb_location=None,
        switch_location=s_any,
        switch_phase_location=None,
        switch_comb_location=None,
        switch_locations_by_person=switch_locs,
        exp_boundaries=float(raw["exp_boundaries"]),  # type: ignore[arg-type]
        exp_switches_total=float(raw["exp_switches_total"]),  # type: ignore[arg-type]
        exp_switches_p0=float(raw["exp_switches_p0"]),  # type: ignore[arg-type]
        exp_switches_by_person=exp_map,
        p_left_bound=None,
        p_left_comb=None,
        p_left_any=None,
        ord_comb=None,
        nonshared_phased_dropout_prob=None,
        nonshared_unorientable_prob=None,
        nonshared_opposite_bridge_prob=None,
        orientation=track,
    )


def _bin_bounds(counts_1d: np.ndarray) -> tuple[int | None, int | None]:
    nz = np.flatnonzero(counts_1d > 0)
    if len(nz) == 0:
        return None, None
    return int(nz[0]), int(nz[-1])


def _run_model_views(
    model: FactoredModel,
    validated: ValidatedPhaseInput,
    indices: np.ndarray,
    fit_start_cm: float,
    fit_span_cm: float,
    n_bins: int,
    config: PhaseReviewConfig,
    *,
    include_orientation: bool = True,
) -> tuple[np.ndarray, bool, np.ndarray, dict[str, dict[str, object]], dict[str, dict[str, object]]]:
    y_sub = validated.y[indices]
    ones_sub = validated.ones[indices].astype(np.float64)
    zeros_sub = validated.zeros[indices].astype(np.float64)
    af_sub = (ones_sub + 0.5) / (ones_sub + zeros_sub + 1.0)
    tv_sub = validated.tv[indices]
    x_sub = np.clip((validated.cm[indices] - fit_start_cm) / fit_span_cm, 0.0, 1.0)

    counts, eligible, E, half_counts = model.evidence(y_sub, af_sub, tv_sub, x_sub, n_bins)
    E_all = E[0] + E[1]

    sp_views = {
        "pooled": model.sumprod(
            E_all,
            fit_span_cm,
            tau=config.tau,
            class_priors=config.class_priors,
            need_per_bin=include_orientation,
            min_orientable=config.min_orientable_prob,
        ),
        "ts": model.sumprod(
            E[0],
            fit_span_cm,
            tau=config.tau,
            class_priors=config.class_priors,
            need_per_bin=False,
            min_orientable=config.min_orientable_prob,
        ),
        "tv": model.sumprod(
            E[1],
            fit_span_cm,
            tau=config.tau,
            class_priors=config.class_priors,
            need_per_bin=False,
            min_orientable=config.min_orientable_prob,
        ),
    }
    fh_views = {
        "pooled": model.fhmm(
            E_all,
            fit_span_cm,
            rho_z=config.rho_z,
            rho_phi=config.rho_phi,
            tau=config.tau,
            min_orientable=config.min_orientable_prob,
        ),
        "ts": model.fhmm(
            E[0],
            fit_span_cm,
            rho_z=config.rho_z,
            rho_phi=config.rho_phi,
            tau=config.tau,
            min_orientable=config.min_orientable_prob,
        ),
        "tv": model.fhmm(
            E[1],
            fit_span_cm,
            rho_z=config.rho_z,
            rho_phi=config.rho_phi,
            tau=config.tau,
            min_orientable=config.min_orientable_prob,
        ),
    }
    return counts, eligible, half_counts, sp_views, fh_views


def _review_holdout_sites(
    validated: ValidatedPhaseInput,
    fit_start_cm: float,
    fit_span_cm: float,
    n_bins: int,
    sp_track: OrientationTrack | None,
    fh_track: OrientationTrack | None,
    eligible: bool,
    config: PhaseReviewConfig,
) -> tuple[HeldOutAlleleReview, ...]:
    """Review held-out focal sites strictly from the fitted orientation tracks.

    Never reads partner observations at held-out sites.
    """
    holdout_idx = np.flatnonzero(validated.window_mask & validated.holdout_mask)
    if len(holdout_idx) == 0:
        return ()

    rows: list[HeldOutAlleleReview] = []
    for idx in holdout_idx:
        i = int(idx)
        cm_i = float(validated.cm[i])
        x_i = float(np.clip((cm_i - fit_start_cm) / fit_span_cm, 0.0, 1.0)) if fit_span_cm > 0 else 0.0
        b = min(max(int(np.floor(x_i * n_bins)), 0), n_bins - 1)
        h0 = int(validated.p0_alleles[i, 0])
        h1 = int(validated.p0_alleles[i, 1])

        if h0 < 0 or h1 < 0:
            rows.append(
                HeldOutAlleleReview(
                    site_index=i,
                    bp=int(validated.bp[i]),
                    cm=cm_i,
                    tv=bool(validated.tv[i]),
                    bin_index=b,
                    p0_heterozygous=False,
                    p0_alleles=None,
                    sp_common=None,
                    sp_orientable=None,
                    sp_col0=None,
                    fh_common=None,
                    fh_orientable=None,
                    fh_col0=None,
                    selected_col=None,
                    selected_allele=None,
                    p_allele1_sp=None,
                    p_allele1_fh=None,
                    status="p0_missing",
                )
            )
            continue

        het = h0 != h1
        if sp_track is None or fh_track is None or not eligible:
            rows.append(
                HeldOutAlleleReview(
                    site_index=i,
                    bp=int(validated.bp[i]),
                    cm=cm_i,
                    tv=bool(validated.tv[i]),
                    bin_index=b,
                    p0_heterozygous=het,
                    p0_alleles=(h0, h1),
                    sp_common=float(sp_track.bin_common[b]) if sp_track is not None else None,
                    sp_orientable=float(sp_track.bin_orientable[b]) if sp_track is not None else None,
                    sp_col0=(
                        float(sp_track.bin_col0[b])
                        if (sp_track is not None and np.isfinite(sp_track.bin_col0[b]))
                        else None
                    ),
                    fh_common=float(fh_track.bin_common[b]) if fh_track is not None else None,
                    fh_orientable=float(fh_track.bin_orientable[b]) if fh_track is not None else None,
                    fh_col0=(
                        float(fh_track.bin_col0[b])
                        if (fh_track is not None and np.isfinite(fh_track.bin_col0[b]))
                        else None
                    ),
                    selected_col=None,
                    selected_allele=None,
                    p_allele1_sp=None,
                    p_allele1_fh=None,
                    status="not_heterozygous" if not het else "unresolved_insufficient_data",
                )
            )
            continue

        sp_c = float(sp_track.bin_common[b])
        sp_o = float(sp_track.bin_orientable[b])
        sp_c0_raw = float(sp_track.bin_col0[b])
        sp_c0 = sp_c0_raw if np.isfinite(sp_c0_raw) else None

        fh_c = float(fh_track.bin_common[b])
        fh_o = float(fh_track.bin_orientable[b])
        fh_c0_raw = float(fh_track.bin_col0[b])
        fh_c0 = fh_c0_raw if np.isfinite(fh_c0_raw) else None

        p1_sp = (sp_c0 * h0 + (1.0 - sp_c0) * h1) if sp_c0 is not None else None
        p1_fh = (fh_c0 * h0 + (1.0 - fh_c0) * h1) if fh_c0 is not None else None

        if not het:
            status = "not_heterozygous"
            sel_col, sel_al = None, None
        elif sp_c < config.allele_min_common or fh_c < config.allele_min_common:
            status = "unresolved_low_sharing"
            sel_col, sel_al = None, None
        elif (
            sp_o < config.allele_min_orientable
            or fh_o < config.allele_min_orientable
            or sp_c0 is None
            or fh_c0 is None
        ):
            status = "unresolved_unorientable"
            sel_col, sel_al = None, None
        else:
            sp_dir = max(sp_c0, 1.0 - sp_c0)
            fh_dir = max(fh_c0, 1.0 - fh_c0)
            if sp_dir < config.allele_min_orientation or fh_dir < config.allele_min_orientation:
                status = "unresolved_low_orientation_confidence"
                sel_col, sel_al = None, None
            else:
                sp_pick = 0 if sp_c0 >= 0.5 else 1
                fh_pick = 0 if fh_c0 >= 0.5 else 1
                if sp_pick != fh_pick:
                    status = "unresolved_model_disagreement"
                    sel_col, sel_al = None, None
                else:
                    status = "selected"
                    sel_col = sp_pick
                    sel_al = h0 if sp_pick == 0 else h1

        rows.append(
            HeldOutAlleleReview(
                site_index=i,
                bp=int(validated.bp[i]),
                cm=cm_i,
                tv=bool(validated.tv[i]),
                bin_index=b,
                p0_heterozygous=het,
                p0_alleles=(h0, h1),
                sp_common=sp_c,
                sp_orientable=sp_o,
                sp_col0=sp_c0,
                fh_common=fh_c,
                fh_orientable=fh_o,
                fh_col0=fh_c0,
                selected_col=sel_col,
                selected_allele=sel_al,
                p_allele1_sp=p1_sp,
                p_allele1_fh=p1_fh,
                status=status,
            )
        )
    return tuple(rows)


def review_phase(
    data: Mapping[str, object],
    layout: str,
    window: tuple[int, float, float],
    *,
    config: PhaseReviewConfig | None = None,
    holdout_mask: np.ndarray | None = None,
) -> PhaseReviewResult:
    """Review boundary vs. phase-switch hypotheses on a supplied genetic window.

    This is an experimental, review-only local evidence tool. It never mutates
    caller arrays, never issues Discovery network updates, and keeps event,
    side, ordering, location, and focal-copy orientation strictly separated.
    """
    cfg = PhaseReviewConfig() if config is None else config
    if not isinstance(cfg, PhaseReviewConfig):
        raise ValueError(f"config must be a PhaseReviewConfig instance, got {type(cfg).__name__}")

    validated = validate_review_input(data, layout, window, holdout_mask=holdout_mask)
    win_chrom, win_start, win_end = validated.window
    phased_people = tuple(validated.people[c] for c in validated.phased_cols)

    fit_start_cm, fit_end_cm, fit_span_cm, n_bins = _fit_grid_geometry(validated, cfg)

    win_total = int(validated.window_mask.sum())
    holdout_in_win = int(np.sum(validated.window_mask & validated.holdout_mask))
    non_holdout_win = validated.window_mask & (~validated.holdout_mask)
    denom_win = int(non_holdout_win.sum())

    per_person_obs = {}
    per_person_miss = {}
    for j, name in enumerate(validated.people):
        n_obs = int(np.sum(non_holdout_win & (validated.y[:, j] >= 0)))
        per_person_obs[name] = n_obs
        per_person_miss[name] = float(1.0 - n_obs / denom_win) if denom_win > 0 else 1.0

    selected, ref_filtered, joint_pre_thin = _select_fitting_indices(
        validated, cfg.min_ref_alleles, cfg.thinning_cm, cfg.hash_buckets, cfg.thin_before_joint
    )
    selected_ts = selected[~validated.tv[selected]]
    selected_tv = selected[validated.tv[selected]]

    used_cm = validated.cm[selected]
    first_used_cm = float(used_cm[0]) if len(used_cm) else None
    last_used_cm = float(used_cm[-1]) if len(used_cm) else None
    left_empty_cm = float(max(0.0, first_used_cm - fit_start_cm)) if first_used_cm is not None else fit_span_cm
    right_empty_cm = float(max(0.0, fit_end_cm - last_used_cm)) if last_used_cm is not None else fit_span_cm

    gap_cm, gap_start, gap_end = _max_gap(used_cm, fit_start_cm, fit_end_cm)
    gap_ts, _, _ = _max_gap(validated.cm[selected_ts], fit_start_cm, fit_end_cm)
    gap_tv, _, _ = _max_gap(validated.cm[selected_tv], fit_start_cm, fit_end_cm)

    warnings_list: list[str] = []
    flags_set: set[str] = set()
    if not validated.phase_blocks_verified:
        warnings_list.append("phase_blocks_unverified")

    if len(selected) == 0 or fit_span_cm <= 0.0:
        coverage = CoverageAudit(
            window_chrom=win_chrom,
            window_start_cm=win_start,
            window_end_cm=win_end,
            fit_start_cm=fit_start_cm,
            fit_end_cm=fit_end_cm,
            fit_span_cm=fit_span_cm,
            n_bins=n_bins,
            window_markers_total=win_total,
            holdout_markers_in_window=holdout_in_win,
            ref_filtered_in_window=ref_filtered,
            joint_observed_pre_thin=joint_pre_thin,
            used_total=0,
            used_ts=0,
            used_tv=0,
            half_counts_ts=(0, 0),
            half_counts_tv=(0, 0),
            eligible=False,
            per_person_observed=per_person_obs,
            per_person_missing_rate=per_person_miss,
            first_used_cm=None,
            last_used_cm=None,
            left_empty_flank_cm=fit_span_cm,
            right_empty_flank_cm=fit_span_cm,
            max_gap_cm=None,
            max_gap_start_cm=None,
            max_gap_end_cm=None,
            max_gap_ts_cm=None,
            max_gap_tv_cm=None,
            selected_indices_sha256=_indices_digest(selected),
            selected_ts_indices_sha256=_indices_digest(selected_ts),
            selected_tv_indices_sha256=_indices_digest(selected_tv),
        )
        holdout_rows = _review_holdout_sites(validated, fit_start_cm, fit_span_cm, n_bins, None, None, False, cfg)
        warnings_list.append("no_usable_joint_markers")
        return PhaseReviewResult(
            status="insufficient_data",
            review_only=True,
            calibrated=cfg.calibrated,
            profile_name=cfg.profile_name,
            calibration_source=cfg.calibration_source,
            layout=layout,
            people=validated.people,
            phased_people=phased_people,
            window=validated.window,
            phase_blocks_verified=validated.phase_blocks_verified,
            event_label="unresolved",
            event_reason="no_usable_joint_markers",
            shared_side="unresolved",
            p_left_shared=None,
            event_ordering="unresolved",
            ordering_probs=None,
            boundary_location=None,
            switch_location=None,
            orientation_sumprod=None,
            orientation_fhmm=None,
            sumprod_pooled=None,
            sumprod_ts=None,
            sumprod_tv=None,
            fhmm_pooled=None,
            fhmm_ts=None,
            fhmm_tv=None,
            flags=(),
            warnings=tuple(dict.fromkeys(warnings_list)),
            sensitivity=(),
            holdout_alleles=holdout_rows,
            coverage=coverage,
            config=cfg,
            provenance=dict(
                input_sha256=validated.input_sha256,
                selected_indices_sha256=coverage.selected_indices_sha256,
                selected_ts_indices_sha256=coverage.selected_ts_indices_sha256,
                selected_tv_indices_sha256=coverage.selected_tv_indices_sha256,
                phase_blocks_verified=validated.phase_blocks_verified,
                study40_reference_commit=STUDY40_REFERENCE_COMMIT,
                version="0.1.0-experimental",
            ),
        )

    model = factored_model(layout, error=cfg.error)
    counts, eligible, half_counts, sp_raw, fh_raw = _run_model_views(
        model, validated, selected, fit_start_cm, fit_span_cm, n_bins, cfg, include_orientation=True
    )

    counts_all = counts[0] + counts[1]
    first_bin_all, last_bin_all = _bin_bounds(counts_all)
    first_bin_ts, last_bin_ts = _bin_bounds(counts[0])
    first_bin_tv, last_bin_tv = _bin_bounds(counts[1])

    sp_pooled = _summarize_sumprod(
        sp_raw["pooled"], fit_start_cm, fit_span_cm, n_bins, first_bin_all, last_bin_all, cfg, True
    )
    sp_ts = _summarize_sumprod(sp_raw["ts"], fit_start_cm, fit_span_cm, n_bins, first_bin_ts, last_bin_ts, cfg, False)
    sp_tv = _summarize_sumprod(sp_raw["tv"], fit_start_cm, fit_span_cm, n_bins, first_bin_tv, last_bin_tv, cfg, False)

    fh_pooled = _summarize_fhmm(
        fh_raw["pooled"], phased_people, fit_start_cm, fit_span_cm, n_bins, first_bin_all, last_bin_all, cfg, True
    )
    fh_ts = _summarize_fhmm(
        fh_raw["ts"], phased_people, fit_start_cm, fit_span_cm, n_bins, first_bin_ts, last_bin_ts, cfg, False
    )
    fh_tv = _summarize_fhmm(
        fh_raw["tv"], phased_people, fit_start_cm, fit_span_cm, n_bins, first_bin_tv, last_bin_tv, cfg, False
    )

    coverage = CoverageAudit(
        window_chrom=win_chrom,
        window_start_cm=win_start,
        window_end_cm=win_end,
        fit_start_cm=fit_start_cm,
        fit_end_cm=fit_end_cm,
        fit_span_cm=fit_span_cm,
        n_bins=n_bins,
        window_markers_total=win_total,
        holdout_markers_in_window=holdout_in_win,
        ref_filtered_in_window=ref_filtered,
        joint_observed_pre_thin=joint_pre_thin,
        used_total=int(len(selected)),
        used_ts=int(counts[0].sum()),
        used_tv=int(counts[1].sum()),
        half_counts_ts=(int(half_counts[0, 0]), int(half_counts[0, 1])),
        half_counts_tv=(int(half_counts[1, 0]), int(half_counts[1, 1])),
        eligible=bool(eligible),
        per_person_observed=per_person_obs,
        per_person_missing_rate=per_person_miss,
        first_used_cm=first_used_cm,
        last_used_cm=last_used_cm,
        left_empty_flank_cm=left_empty_cm,
        right_empty_flank_cm=right_empty_cm,
        max_gap_cm=gap_cm,
        max_gap_start_cm=gap_start,
        max_gap_end_cm=gap_end,
        max_gap_ts_cm=gap_ts,
        max_gap_tv_cm=gap_tv,
        selected_indices_sha256=_indices_digest(selected),
        selected_ts_indices_sha256=_indices_digest(selected_ts),
        selected_tv_indices_sha256=_indices_digest(selected_tv),
    )

    event_label, event_reason = _classify_event_label(
        sp_pooled.post, sp_ts.post, sp_tv.post, eligible, cfg.theta_conf, cfg.theta_tv
    )

    # Layer 2: Side support (strictly separate from event & location).
    if event_label in ("continuous", "phase_error"):
        shared_side = "both"
        p_left_shared: float | None = None
    elif event_label == "background_subgroup":
        shared_side = "neither"
        p_left_shared = None
    elif event_label in ("genuine_boundary", "combined"):
        p_left = sp_pooled.p_left_bound if event_label == "genuine_boundary" else sp_pooled.p_left_comb
        assert p_left is not None
        p_left_shared = float(p_left)
        if p_left >= cfg.side_conf:
            shared_side = "left"
        elif 1.0 - p_left >= cfg.side_conf:
            shared_side = "right"
        else:
            shared_side = "unresolved"
    else:
        shared_side = "unresolved"
        p_left_shared = sp_pooled.p_left_any

    # Layer 3: Ordering support (only under supported combined event).
    ord_comb = sp_pooled.ord_comb
    assert ord_comb is not None
    if event_label == "combined":
        if ord_comb["s_eq_b"] < 0.15 and max(ord_comb["s_lt_b"], ord_comb["s_gt_b"]) >= cfg.ordering_conf:
            event_ordering = "s_lt_b" if ord_comb["s_lt_b"] >= ord_comb["s_gt_b"] else "s_gt_b"
        else:
            event_ordering = "unresolved"
    else:
        event_ordering = "unresolved"

    # Layer 4: Top-level locations only when event class includes that feature.
    if event_label == "genuine_boundary":
        top_b_loc = sp_pooled.boundary_bound_location
        top_s_loc = None
    elif event_label == "phase_error":
        top_b_loc = None
        top_s_loc = sp_pooled.switch_phase_location
    elif event_label == "combined":
        top_b_loc = sp_pooled.boundary_comb_location
        top_s_loc = sp_pooled.switch_comb_location
    else:
        top_b_loc = None
        top_s_loc = None

    # Identifiability, model-disagreement, and misspecification flags.
    boundary_plausible = (
        sp_pooled.post["genuine_boundary"] + sp_pooled.post["combined"] >= 0.20
        or sp_pooled.map_class in ("genuine_boundary", "combined")
    )
    switch_plausible = (
        sp_pooled.post["phase_error"] + sp_pooled.post["combined"] >= 0.20
        or sp_pooled.map_class in ("phase_error", "combined")
        or fh_pooled.map_class in ("phase_error", "combined")
    )

    if boundary_plausible and (
        (sp_pooled.nonshared_phased_dropout_prob is not None and sp_pooled.nonshared_phased_dropout_prob >= 0.25)
        or (sp_pooled.nonshared_unorientable_prob is not None and sp_pooled.nonshared_unorientable_prob >= 0.50)
    ):
        flags_set.add("phased_dropout_unidentifiable")

    if boundary_plausible and (
        sp_pooled.nonshared_opposite_bridge_prob is not None and sp_pooled.nonshared_opposite_bridge_prob >= 0.25
    ):
        # Algebraically confounded whenever boundary is genuine_boundary or b/s are not cleanly separated.
        if (
            sp_pooled.map_class != "combined"
            or ord_comb["s_eq_b"] >= 0.10
            or _raw_intervals_overlap(sp_pooled.boundary_comb_location, sp_pooled.switch_comb_location)
        ):
            flags_set.add("coincident_opposite_copy")

    if (sp_pooled.map_class == "combined" or sp_pooled.post["combined"] >= 0.20) and (
        ord_comb["s_eq_b"] >= 0.15
        or max(ord_comb["s_lt_b"], ord_comb["s_gt_b"]) < cfg.ordering_conf
        or _raw_intervals_overlap(sp_pooled.boundary_comb_location, sp_pooled.switch_comb_location)
    ):
        flags_set.add("coincident_ordering_unidentifiable")

    if switch_plausible:
        flags_set.add("germline_recombination_ambiguous")

    if sp_pooled.map_class != fh_pooled.map_class:
        flags_set.add("model_class_disagreement")

    if fh_pooled.exp_switches_total is not None and (
        fh_pooled.exp_switches_total >= 1.4
        or (
            fh_pooled.exp_switches_by_person is not None
            and any(v >= 1.4 for v in fh_pooled.exp_switches_by_person.values())
        )
    ):
        flags_set.add("multi_switch_mimic")

    if fh_pooled.exp_boundaries is not None and fh_pooled.exp_boundaries >= 1.4:
        flags_set.add("multi_boundary_possible")

    # Empty-flank and open-interval warnings.
    if first_bin_all is not None and first_bin_all > 0:
        warnings_list.append("empty_left_flank")
    if last_bin_all is not None and last_bin_all < n_bins - 1:
        warnings_list.append("empty_right_flank")

    active_locs = [loc for loc in (top_b_loc, top_s_loc) if loc is not None]
    if not active_locs:
        if sp_pooled.map_class in ("genuine_boundary", "combined"):
            active_locs.append(sp_pooled.boundary_location)  # type: ignore[arg-type]
        if sp_pooled.map_class in ("phase_error", "combined"):
            active_locs.append(sp_pooled.switch_location)  # type: ignore[arg-type]
    if any(loc.open_left for loc in active_locs if loc is not None):
        warnings_list.append("open_left_interval")
    if any(loc.open_right for loc in active_locs if loc is not None):
        warnings_list.append("open_right_interval")
    flank_check_locs = [
        (sp_pooled.post["genuine_boundary"], sp_pooled.boundary_bound_location),
        (sp_pooled.post["combined"], sp_pooled.boundary_comb_location),
        (sp_pooled.post["phase_error"], sp_pooled.switch_phase_location),
        (sp_pooled.post["combined"], sp_pooled.switch_comb_location),
    ]
    if any(
        prob >= 0.05 and loc is not None and (loc.left_flank_mass >= 0.05 or loc.right_flank_mass >= 0.05)
        for prob, loc in flank_check_locs
    ):
        warnings_list.append("empty_flank_posterior_mass")
    if not eligible:
        warnings_list.append("below_marker_eligibility_threshold")

    # Sensitivity sweeps (thinning and error), always preserving holdout exclusion.
    sensitivity_rows: list[SensitivityEntry] = []
    if cfg.run_sensitivity:
        for step_cm in cfg.thinning_sensitivity_cm:
            s_idx, _, _ = _select_fitting_indices(
                validated, cfg.min_ref_alleles, step_cm, cfg.hash_buckets, cfg.thin_before_joint
            )
            if len(s_idx) == 0:
                sensitivity_rows.append(
                    SensitivityEntry(
                        axis="thinning",
                        value=float(step_cm),
                        used_ts=0,
                        used_tv=0,
                        eligible=False,
                        event_label="unresolved",
                        sumprod_map="unresolved",
                        sumprod_map_prob=0.0,
                        fhmm_map="unresolved",
                        fhmm_map_prob=0.0,
                        boundary_map_cm=None,
                        switch_map_cm=None,
                    )
                )
                continue
            s_cnt, s_elig, _, s_sp, s_fh = _run_model_views(
                model, validated, s_idx, fit_start_cm, fit_span_cm, n_bins, cfg, include_orientation=False
            )
            s_label, _ = _classify_event_label(
                s_sp["pooled"]["post"],  # type: ignore[arg-type]
                s_sp["ts"]["post"],  # type: ignore[arg-type]
                s_sp["tv"]["post"],  # type: ignore[arg-type]
                s_elig,
                cfg.theta_conf,
                cfg.theta_tv,
            )
            b_rel = float(s_sp["pooled"]["b_any"]["map_cm"])  # type: ignore[index]
            sw_rel = float(s_sp["pooled"]["s_any"]["map_cm"])  # type: ignore[index]
            sensitivity_rows.append(
                SensitivityEntry(
                    axis="thinning",
                    value=float(step_cm),
                    used_ts=int(s_cnt[0].sum()),
                    used_tv=int(s_cnt[1].sum()),
                    eligible=bool(s_elig),
                    event_label=s_label,
                    sumprod_map=str(s_sp["pooled"]["map_class"]),
                    sumprod_map_prob=float(s_sp["pooled"]["map_prob"]),  # type: ignore[arg-type]
                    fhmm_map=str(s_fh["pooled"]["map_class"]),
                    fhmm_map_prob=float(s_fh["pooled"]["map_prob"]),  # type: ignore[arg-type]
                    boundary_map_cm=(fit_start_cm + b_rel) if np.isfinite(b_rel) else None,
                    switch_map_cm=(fit_start_cm + sw_rel) if np.isfinite(sw_rel) else None,
                )
            )

        for err_val in cfg.error_sensitivity:
            e_model = factored_model(layout, error=err_val)
            e_cnt, e_elig, _, e_sp, e_fh = _run_model_views(
                e_model, validated, selected, fit_start_cm, fit_span_cm, n_bins, cfg, include_orientation=False
            )
            e_label, _ = _classify_event_label(
                e_sp["pooled"]["post"],  # type: ignore[arg-type]
                e_sp["ts"]["post"],  # type: ignore[arg-type]
                e_sp["tv"]["post"],  # type: ignore[arg-type]
                e_elig,
                cfg.theta_conf,
                cfg.theta_tv,
            )
            b_rel = float(e_sp["pooled"]["b_any"]["map_cm"])  # type: ignore[index]
            sw_rel = float(e_sp["pooled"]["s_any"]["map_cm"])  # type: ignore[index]
            sensitivity_rows.append(
                SensitivityEntry(
                    axis="error",
                    value=float(err_val),
                    used_ts=int(e_cnt[0].sum()),
                    used_tv=int(e_cnt[1].sum()),
                    eligible=bool(e_elig),
                    event_label=e_label,
                    sumprod_map=str(e_sp["pooled"]["map_class"]),
                    sumprod_map_prob=float(e_sp["pooled"]["map_prob"]),  # type: ignore[arg-type]
                    fhmm_map=str(e_fh["pooled"]["map_class"]),
                    fhmm_map_prob=float(e_fh["pooled"]["map_prob"]),  # type: ignore[arg-type]
                    boundary_map_cm=(fit_start_cm + b_rel) if np.isfinite(b_rel) else None,
                    switch_map_cm=(fit_start_cm + sw_rel) if np.isfinite(sw_rel) else None,
                )
            )

        if any(row.eligible and row.event_label != event_label for row in sensitivity_rows):
            warnings_list.append("sensitivity_label_shift")

    holdout_rows = _review_holdout_sites(
        validated,
        fit_start_cm,
        fit_span_cm,
        n_bins,
        sp_pooled.orientation,
        fh_pooled.orientation,
        eligible,
        cfg,
    )

    return PhaseReviewResult(
        status="reviewed",
        review_only=True,
        calibrated=cfg.calibrated,
        profile_name=cfg.profile_name,
        calibration_source=cfg.calibration_source,
        layout=layout,
        people=validated.people,
        phased_people=phased_people,
        window=validated.window,
        phase_blocks_verified=validated.phase_blocks_verified,
        event_label=event_label,
        event_reason=event_reason,
        shared_side=shared_side,
        p_left_shared=p_left_shared,
        event_ordering=event_ordering,
        ordering_probs=ord_comb,
        boundary_location=top_b_loc,
        switch_location=top_s_loc,
        orientation_sumprod=sp_pooled.orientation,
        orientation_fhmm=fh_pooled.orientation,
        sumprod_pooled=sp_pooled,
        sumprod_ts=sp_ts,
        sumprod_tv=sp_tv,
        fhmm_pooled=fh_pooled,
        fhmm_ts=fh_ts,
        fhmm_tv=fh_tv,
        flags=tuple(sorted(flags_set)),
        warnings=tuple(dict.fromkeys(warnings_list)),
        sensitivity=tuple(sensitivity_rows),
        holdout_alleles=holdout_rows,
        coverage=coverage,
        config=cfg,
        provenance=dict(
            input_sha256=validated.input_sha256,
            selected_indices_sha256=coverage.selected_indices_sha256,
            selected_ts_indices_sha256=coverage.selected_ts_indices_sha256,
            selected_tv_indices_sha256=coverage.selected_tv_indices_sha256,
            phase_blocks_verified=validated.phase_blocks_verified,
            study40_reference_commit=STUDY40_REFERENCE_COMMIT,
            version="0.1.0-experimental",
        ),
    )
