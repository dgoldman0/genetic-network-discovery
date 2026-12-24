"""Strict input validation and typed observation wrappers for phase review."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from hashlib import sha256
from typing import Literal

import numpy as np

LAYOUTS = ("PDS", "PSS", "PDDS", "PPS")
MAX_WINDOW_CM = 1000.0


@dataclass(frozen=True)
class PhaseBreak:
    """Explicit interior phase-block discontinuity for a phased participant."""

    chrom: int
    position: float | int
    unit: Literal["bp", "cm"]

    def __post_init__(self) -> None:
        if isinstance(self.chrom, bool) or not isinstance(self.chrom, (int, np.integer)):
            raise ValueError("PhaseBreak.chrom must be an integer autosome in 1..22")
        chrom_int = int(self.chrom)
        if not 1 <= chrom_int <= 22:
            raise ValueError(f"PhaseBreak.chrom must be in 1..22, got {chrom_int}")
        object.__setattr__(self, "chrom", chrom_int)

        if self.unit not in ("bp", "cm"):
            raise ValueError(f"PhaseBreak.unit must be 'bp' or 'cm', got {self.unit!r}")
        if isinstance(self.position, bool):
            raise ValueError("PhaseBreak.position must not be a boolean")
        if self.unit == "bp":
            if not isinstance(self.position, (int, np.integer)):
                raise ValueError("PhaseBreak.position must be an integer when unit='bp'")
            pos_val = int(self.position)
            if pos_val < 1:
                raise ValueError(f"PhaseBreak bp position must be positive, got {pos_val}")
            object.__setattr__(self, "position", pos_val)
        else:
            if not isinstance(self.position, (int, float, np.integer, np.floating)):
                raise ValueError("PhaseBreak.position must be finite numeric when unit='cm'")
            pos_val = float(self.position)
            if not np.isfinite(pos_val) or pos_val < 0.0:
                raise ValueError(f"PhaseBreak cM position must be finite and >= 0, got {pos_val}")
            object.__setattr__(self, "position", pos_val)


@dataclass(frozen=True)
class PhasedDiploid:
    """Ordered diploid haplotypes of shape (M, 2) with values in {-1, 0, 1}.

    Half-missing sites such as (0, -1) or (-1, 1) are rejected. Optional
    `observed` boolean mask explicitly marks missing sites. Optional
    `phase_blocks` (length M) and `phase_breaks` supply continuity metadata.
    """

    alleles: np.ndarray
    observed: np.ndarray | None = None
    phase_blocks: np.ndarray | Sequence[object] | None = None
    phase_breaks: Sequence[PhaseBreak] = ()


@dataclass(frozen=True)
class UnphasedDiploid:
    """Unphased diploid dosage of shape (M,) with values in {-1, 0, 1, 2}."""

    dosage: np.ndarray
    observed: np.ndarray | None = None


@dataclass(frozen=True)
class SingleAllele:
    """Pseudo-haploid single-allele draw of shape (M,) with values in {-1, 0, 1}.

    Legacy single-allele missing code 2 is explicitly rejected to avoid
    silent confusion with diploid dosage.
    """

    allele: np.ndarray
    observed: np.ndarray | None = None


@dataclass(frozen=True)
class ValidatedPhaseInput:
    """Immutable, validated input arrays for phase_review."""

    layout: str
    people: tuple[str, ...]
    phased_cols: tuple[int, ...]
    window: tuple[int, float, float]
    chrom: np.ndarray
    bp: np.ndarray
    cm: np.ndarray
    tv: np.ndarray
    ones: np.ndarray
    zeros: np.ndarray
    y: np.ndarray  # (M, n) int8 encoded: P in {-1,0,1,2,3}, D in {-1,0,1,2}, S in {-1,0,1}
    p0_alleles: np.ndarray  # (M, 2) int8 in {-1, 0, 1}
    holdout_mask: np.ndarray  # (M,) bool
    window_mask: np.ndarray  # (M,) bool
    phase_blocks_verified: bool
    input_sha256: str


def _as_strict_int_array(value: object, name: str) -> np.ndarray:
    arr = np.asarray(value)
    if arr.dtype == np.bool_ or arr.dtype.kind not in ("i", "u"):
        raise ValueError(f"{name} must be an integer array (not bool or float), got dtype {arr.dtype}")
    return arr


def _as_strict_bool_array(value: object, name: str, expected_len: int) -> np.ndarray:
    arr = np.asarray(value)
    if arr.dtype != np.bool_ or arr.ndim != 1 or arr.shape[0] != expected_len:
        raise ValueError(
            f"{name} must be a 1D boolean array of length {expected_len}, "
            f"got shape {arr.shape} and dtype {arr.dtype}"
        )
    out = np.array(arr, dtype=bool, copy=True)
    out.setflags(write=False)
    return out


def _as_marker_stage(value: object) -> str:
    if isinstance(value, np.ndarray) and value.ndim == 0 and value.dtype.kind in ("U", "S"):
        raw = value.item()
        if isinstance(raw, bytes):
            raw = raw.decode("utf-8")
        return str(raw)
    if isinstance(value, (str, np.str_)):
        return str(value)
    raise ValueError(f"marker_stage must be the string 'unspaced', got {type(value).__name__}")


def _validate_window(window: object) -> tuple[int, float, float]:
    if not isinstance(window, Sequence) or isinstance(window, (str, bytes)) or len(window) != 3:
        raise ValueError("window must be a 3-tuple (chrom, start_cm, end_cm)")
    chrom_raw, start_raw, end_raw = window
    if isinstance(chrom_raw, bool) or not isinstance(chrom_raw, (int, np.integer)):
        raise ValueError("window chromosome must be an integer in 1..22")
    chrom = int(chrom_raw)
    if not 1 <= chrom <= 22:
        raise ValueError(f"window chromosome must be in 1..22, got {chrom}")
    if isinstance(start_raw, bool) or isinstance(end_raw, bool):
        raise ValueError("window cM bounds must be finite numbers, not booleans")
    if not isinstance(start_raw, (int, float, np.integer, np.floating)) or not isinstance(
        end_raw, (int, float, np.integer, np.floating)
    ):
        raise ValueError("window cM bounds must be finite numbers")
    start_cm = float(start_raw)
    end_cm = float(end_raw)
    if not (np.isfinite(start_cm) and np.isfinite(end_cm)):
        raise ValueError("window cM bounds must be finite")
    if not (0.0 <= start_cm < end_cm):
        raise ValueError(f"window bounds must satisfy 0 <= start_cm < end_cm, got ({start_cm}, {end_cm})")
    if end_cm - start_cm > MAX_WINDOW_CM:
        raise ValueError(
            f"window span {end_cm - start_cm:.3f} cM exceeds maximum supported span ({MAX_WINDOW_CM} cM)"
        )
    return chrom, start_cm, end_cm


def _normalize_block_id(val: object) -> object | None:
    """Return a canonical hashable block ID, or None if missing/invalid."""
    if val is None:
        return None
    if isinstance(val, np.generic):
        val = val.item()
    if isinstance(val, bool):
        raise ValueError("phase_blocks entries must not be boolean")
    if isinstance(val, (int, np.integer)):
        iv = int(val)
        return None if iv < 0 else iv
    if isinstance(val, float):
        if not np.isfinite(val):
            return None
        if val < 0:
            return None
        if float(int(val)) != val:
            raise ValueError(f"Non-integer float phase block identifier: {val!r}")
        return int(val)
    if isinstance(val, bytes):
        val = val.decode("utf-8")
    if isinstance(val, str):
        stripped = val.strip()
        return None if not stripped else stripped
    raise ValueError(f"Unsupported phase block identifier type: {type(val).__name__}")


def _extract_top_level_phase_meta(
    data: Mapping[str, object],
    key: str,
    people: tuple[str, ...],
    phased_cols: tuple[int, ...],
) -> dict[int, object]:
    if key not in data or data[key] is None:
        return {}
    raw = data[key]
    out: dict[int, object] = {}
    if isinstance(raw, Mapping):
        known = set(people)
        phased_names = {people[c]: c for c in phased_cols}
        for name, val in raw.items():
            if name not in known:
                raise ValueError(f"{key} references unknown participant {name!r}")
            if name not in phased_names:
                raise ValueError(f"{key} supplied for non-phased participant {name!r}")
            out[phased_names[name]] = val
        return out
    if isinstance(raw, Sequence) and not isinstance(raw, (str, bytes)):
        if len(raw) == len(phased_cols):
            for col, val in zip(phased_cols, raw):
                if val is not None:
                    out[col] = val
            return out
        raise ValueError(
            f"{key} sequence length ({len(raw)}) must match number of phased columns ({len(phased_cols)})"
        )
    raise ValueError(f"{key} must be a mapping by person ID or a sequence aligned to phased columns")


def _check_phase_continuity(
    person: str,
    obs_mask: np.ndarray,
    win_mask: np.ndarray,
    bp: np.ndarray,
    window: tuple[int, float, float],
    phase_blocks: object | None,
    phase_breaks: Sequence[PhaseBreak],
    n_markers: int,
) -> bool:
    """Verify phase-block continuity across all observed phased sites in window.

    Returns True iff explicit phase_blocks metadata was supplied and verified
    with at least one observed phased site inside the window (and no breaks).
    """
    win_chrom, start_cm, end_cm = window
    win_indices = np.flatnonzero(win_mask)
    win_bp_min = int(bp[win_indices[0]]) if len(win_indices) else None
    win_bp_max = int(bp[win_indices[-1]]) if len(win_indices) else None

    # Validate explicit phase_breaks regardless of whether phase_blocks was given.
    if phase_breaks is not None:
        if isinstance(phase_breaks, (str, bytes)) or not isinstance(phase_breaks, Sequence):
            raise ValueError(f"phase_breaks for {person!r} must be a sequence of PhaseBreak objects")
        for brk in phase_breaks:
            if not isinstance(brk, PhaseBreak):
                raise ValueError(
                    f"phase_breaks entries for {person!r} must be PhaseBreak instances, "
                    f"got {type(brk).__name__}"
                )
            if brk.chrom != win_chrom:
                continue
            if brk.unit == "cm":
                if start_cm < float(brk.position) < end_cm:
                    raise ValueError(
                        f"Interior phase break for {person!r} at chr{brk.chrom}:{brk.position} cM "
                        f"falls inside window [{start_cm}, {end_cm}) cM"
                    )
            else:
                if win_bp_min is not None and win_bp_max is not None and win_bp_min < int(brk.position) < win_bp_max:
                    raise ValueError(
                        f"Interior phase break for {person!r} at chr{brk.chrom}:{brk.position} bp "
                        f"falls inside window bp span ({win_bp_min}, {win_bp_max})"
                    )

    if phase_blocks is None:
        return False

    if isinstance(phase_blocks, np.ndarray):
        if phase_blocks.ndim != 1 or phase_blocks.shape[0] != n_markers:
            raise ValueError(
                f"phase_blocks for {person!r} must be 1D of length {n_markers}, got shape {phase_blocks.shape}"
            )
        blocks_seq: Sequence[object] = phase_blocks
    elif isinstance(phase_blocks, Sequence) and not isinstance(phase_blocks, (str, bytes)):
        if len(phase_blocks) != n_markers:
            raise ValueError(
                f"phase_blocks for {person!r} must have length {n_markers}, got {len(phase_blocks)}"
            )
        blocks_seq = phase_blocks
    else:
        raise ValueError(f"phase_blocks for {person!r} must be a 1D sequence of length {n_markers}")

    # Check every observed phased site in the window BEFORE joint filtering / holdout.
    obs_in_win = np.flatnonzero(win_mask & obs_mask)
    if len(obs_in_win) == 0:
        return False

    seen: set[object] = set()
    for idx in obs_in_win:
        norm = _normalize_block_id(blocks_seq[int(idx)])
        if norm is None:
            raise ValueError(
                f"Missing or invalid phase_blocks ID for phased participant {person!r} "
                f"at observed window marker index {int(idx)}"
            )
        seen.add(norm)
        if len(seen) > 1:
            ordered = sorted(map(str, seen))
            raise ValueError(
                f"Phased participant {person!r} spans multiple phase blocks inside window "
                f"chr{win_chrom}:{start_cm}-{end_cm} cM: {ordered}"
            )
    return True


def _validate_and_encode_column(
    obs: object,
    kind: str,
    person: str,
    n_markers: int,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Validate one observation column wrapper and return encoded int8 array (+ P alleles if P)."""
    if kind == "P":
        if not isinstance(obs, PhasedDiploid):
            raise ValueError(
                f"Column {person!r} has layout code 'P' and requires a PhasedDiploid wrapper, "
                f"got {type(obs).__name__}"
            )
        arr = _as_strict_int_array(obs.alleles, f"PhasedDiploid.alleles ({person})")
        if arr.ndim != 2 or arr.shape != (n_markers, 2):
            raise ValueError(
                f"PhasedDiploid.alleles for {person!r} must have shape ({n_markers}, 2), got {arr.shape}"
            )
        if np.any((arr < -1) | (arr > 1)):
            raise ValueError(
                f"PhasedDiploid.alleles for {person!r} must contain only values in {{-1, 0, 1}}"
            )
        h0 = arr[:, 0]
        h1 = arr[:, 1]
        half_missing = (h0 == -1) != (h1 == -1)
        if np.any(half_missing):
            bad_idx = int(np.flatnonzero(half_missing)[0])
            raise ValueError(
                f"PhasedDiploid for {person!r} has half-missing haplotype at marker index {bad_idx}"
            )
        alleles_copy = np.array(arr, dtype=np.int8, copy=True)
        if obs.observed is not None:
            obs_mask = _as_strict_bool_array(obs.observed, f"PhasedDiploid.observed ({person})", n_markers)
            if np.any(obs_mask & (h0 == -1)):
                bad_idx = int(np.flatnonzero(obs_mask & (h0 == -1))[0])
                raise ValueError(
                    f"PhasedDiploid for {person!r} has observed=True with missing allele (-1) at index {bad_idx}"
                )
            alleles_copy[~obs_mask, :] = -1
        encoded = np.where(
            alleles_copy[:, 0] >= 0,
            (2 * alleles_copy[:, 0] + alleles_copy[:, 1]).astype(np.int8),
            np.int8(-1),
        )
        alleles_copy.setflags(write=False)
        return encoded, alleles_copy

    if kind == "D":
        if not isinstance(obs, UnphasedDiploid):
            raise ValueError(
                f"Column {person!r} has layout code 'D' and requires an UnphasedDiploid wrapper, "
                f"got {type(obs).__name__}"
            )
        arr = _as_strict_int_array(obs.dosage, f"UnphasedDiploid.dosage ({person})")
        if arr.ndim != 1 or arr.shape != (n_markers,):
            raise ValueError(
                f"UnphasedDiploid.dosage for {person!r} must have shape ({n_markers},), got {arr.shape}"
            )
        if np.any((arr < -1) | (arr > 2)):
            raise ValueError(
                f"UnphasedDiploid.dosage for {person!r} must contain only values in {{-1, 0, 1, 2}}"
            )
        encoded = np.array(arr, dtype=np.int8, copy=True)
        if obs.observed is not None:
            obs_mask = _as_strict_bool_array(obs.observed, f"UnphasedDiploid.observed ({person})", n_markers)
            if np.any(obs_mask & (encoded == -1)):
                bad_idx = int(np.flatnonzero(obs_mask & (encoded == -1))[0])
                raise ValueError(
                    f"UnphasedDiploid for {person!r} has observed=True with missing dosage (-1) at index {bad_idx}"
                )
            encoded[~obs_mask] = -1
        return encoded, None

    if kind == "S":
        if not isinstance(obs, SingleAllele):
            raise ValueError(
                f"Column {person!r} has layout code 'S' and requires a SingleAllele wrapper, "
                f"got {type(obs).__name__}"
            )
        arr = _as_strict_int_array(obs.allele, f"SingleAllele.allele ({person})")
        if arr.ndim != 1 or arr.shape != (n_markers,):
            raise ValueError(
                f"SingleAllele.allele for {person!r} must have shape ({n_markers},), got {arr.shape}"
            )
        if np.any(arr == 2):
            bad_idx = int(np.flatnonzero(arr == 2)[0])
            raise ValueError(
                f"SingleAllele for {person!r} contains legacy missing code 2 at index {bad_idx}; "
                "SingleAllele uses -1 for missing and rejects 2 to prevent silent diploid dosage confusion"
            )
        if np.any((arr < -1) | (arr > 1)):
            raise ValueError(
                f"SingleAllele.allele for {person!r} must contain only values in {{-1, 0, 1}}"
            )
        encoded = np.array(arr, dtype=np.int8, copy=True)
        if obs.observed is not None:
            obs_mask = _as_strict_bool_array(obs.observed, f"SingleAllele.observed ({person})", n_markers)
            if np.any(obs_mask & (encoded == -1)):
                bad_idx = int(np.flatnonzero(obs_mask & (encoded == -1))[0])
                raise ValueError(
                    f"SingleAllele for {person!r} has observed=True with missing allele (-1) at index {bad_idx}"
                )
            encoded[~obs_mask] = -1
        return encoded, None

    raise ValueError(f"Unsupported layout code {kind!r}")


def _compute_input_digest(
    layout: str,
    people: tuple[str, ...],
    window: tuple[int, float, float],
    chrom: np.ndarray,
    bp: np.ndarray,
    cm: np.ndarray,
    tv: np.ndarray,
    ones: np.ndarray,
    zeros: np.ndarray,
    y: np.ndarray,
    holdout_mask: np.ndarray,
) -> str:
    h = sha256()
    h.update(f"phase_review:v0|{layout}|{','.join(people)}|{window[0]}|{window[1]:.12g}|{window[2]:.12g}\n".encode("utf-8"))
    for arr, dtype in (
        (chrom, "<i4"),
        (bp, "<i8"),
        (cm, "<f8"),
        (tv, "u1"),
        (ones, "<i8"),
        (zeros, "<i8"),
        (y, "i1"),
        (holdout_mask, "u1"),
    ):
        h.update(np.ascontiguousarray(arr, dtype=dtype).tobytes())
    return h.hexdigest()


def validate_review_input(
    data: Mapping[str, object],
    layout: str,
    window: tuple[int, float, float],
    *,
    holdout_mask: np.ndarray | None = None,
) -> ValidatedPhaseInput:
    """Validate all inputs, types, coordinates, and phase-block continuity."""
    if not isinstance(layout, str) or layout not in LAYOUTS:
        raise ValueError(f"layout must be one of {LAYOUTS}, got {layout!r}")
    if layout[0] != "P":
        raise ValueError(f"Focal column 0 must be phased ('P'), got layout {layout!r}")

    win = _validate_window(window)

    if not isinstance(data, Mapping):
        raise ValueError("data must be a mapping containing marker and observation fields")

    required = ("people", "marker_stage", "chrom", "bp", "cm", "tv", "ones", "zeros", "observations")
    missing_keys = [k for k in required if k not in data]
    if missing_keys:
        raise ValueError(f"Missing required input fields: {missing_keys}")

    stage = _as_marker_stage(data["marker_stage"])
    if stage != "unspaced":
        raise ValueError(f"phase_review requires marker_stage='unspaced', got {stage!r}")

    raw_people = data["people"]
    if isinstance(raw_people, (str, bytes)) or not isinstance(raw_people, (Sequence, np.ndarray)):
        raise ValueError("people must be a sequence of distinct participant identifiers")
    people_list = []
    for p in list(raw_people):
        if isinstance(p, np.generic):
            p = p.item()
        if not isinstance(p, str) or not p.strip():
            raise ValueError(f"Participant identifiers must be nonempty strings, got {p!r}")
        people_list.append(p.strip())
    if len(people_list) != len(layout):
        raise ValueError(
            f"people length ({len(people_list)}) must match layout {layout!r} length ({len(layout)})"
        )
    if len(set(people_list)) != len(people_list):
        raise ValueError(f"Duplicate participant identifiers in people: {people_list}")
    people = tuple(people_list)

    chrom_raw = _as_strict_int_array(data["chrom"], "chrom")
    if chrom_raw.ndim != 1 or chrom_raw.size == 0:
        raise ValueError("chrom must be a nonempty 1D integer array")
    n_markers = int(chrom_raw.shape[0])
    chrom = np.array(chrom_raw, dtype=np.int32, copy=True)
    if np.any((chrom < 1) | (chrom > 22)):
        raise ValueError("chrom values must be autosomes 1..22")
    if n_markers > 1 and np.any(np.diff(chrom) < 0):
        raise ValueError("chrom must be ordered nondecreasingly")

    bp_raw = _as_strict_int_array(data["bp"], "bp")
    if bp_raw.ndim != 1 or bp_raw.shape[0] != n_markers:
        raise ValueError(f"bp must be a 1D integer array of length {n_markers}")
    bp = np.array(bp_raw, dtype=np.int64, copy=True)
    if np.any(bp < 1):
        raise ValueError("bp positions must be strictly positive (>= 1)")
    same_chr = chrom[1:] == chrom[:-1]
    if n_markers > 1 and np.any(same_chr & (bp[1:] <= bp[:-1])):
        raise ValueError("bp positions must be strictly increasing within each chromosome")

    cm_raw = np.asarray(data["cm"])
    if cm_raw.dtype == np.bool_ or cm_raw.dtype.kind not in ("i", "u", "f"):
        raise ValueError(f"cm must be a finite numeric array, got dtype {cm_raw.dtype}")
    if cm_raw.ndim != 1 or cm_raw.shape[0] != n_markers:
        raise ValueError(f"cm must be a 1D array of length {n_markers}")
    cm = np.array(cm_raw, dtype=np.float64, copy=True)
    if not np.all(np.isfinite(cm)):
        raise ValueError("cm values must be finite")
    if n_markers > 1 and np.any(same_chr & (cm[1:] < cm[:-1])):
        raise ValueError("cm values must be nondecreasing within each chromosome")

    tv = _as_strict_bool_array(data["tv"], "tv", n_markers)

    ones_raw = _as_strict_int_array(data["ones"], "ones")
    zeros_raw = _as_strict_int_array(data["zeros"], "zeros")
    if ones_raw.ndim != 1 or ones_raw.shape[0] != n_markers:
        raise ValueError(f"ones must be a 1D integer array of length {n_markers}")
    if zeros_raw.ndim != 1 or zeros_raw.shape[0] != n_markers:
        raise ValueError(f"zeros must be a 1D integer array of length {n_markers}")
    ones = np.array(ones_raw, dtype=np.int64, copy=True)
    zeros = np.array(zeros_raw, dtype=np.int64, copy=True)
    if np.any(ones < 0) or np.any(zeros < 0):
        raise ValueError("External reference allele counts ones and zeros must be nonnegative")
    if np.any((ones + zeros) <= 0):
        raise ValueError("External reference allele counts must satisfy ones + zeros > 0 at every site")

    raw_obs = data["observations"]
    if isinstance(raw_obs, (str, bytes, np.ndarray)) or not isinstance(raw_obs, Sequence):
        raise ValueError(
            "observations must be a sequence of typed wrappers "
            "(PhasedDiploid, UnphasedDiploid, SingleAllele) matching layout"
        )
    if len(raw_obs) != len(layout):
        raise ValueError(
            f"observations length ({len(raw_obs)}) must match layout {layout!r} length ({len(layout)})"
        )

    encoded_cols: list[np.ndarray] = []
    p0_alleles: np.ndarray | None = None
    for j, (obs, kind, person) in enumerate(zip(raw_obs, layout, people)):
        col_enc, col_p_alleles = _validate_and_encode_column(obs, kind, person, n_markers)
        encoded_cols.append(col_enc)
        if j == 0:
            assert col_p_alleles is not None
            p0_alleles = col_p_alleles
    assert p0_alleles is not None
    y = np.column_stack(encoded_cols).astype(np.int8, copy=False)

    # Resolve holdout_mask (from kwarg or data dict; reject conflicting dual supply).
    data_holdout = data.get("holdout_mask")
    if holdout_mask is not None and data_holdout is not None:
        raise ValueError("Supply holdout_mask either in data or as a keyword argument, not both")
    raw_holdout = holdout_mask if holdout_mask is not None else data_holdout
    if raw_holdout is None:
        holdout = np.zeros(n_markers, dtype=bool)
        holdout.setflags(write=False)
    else:
        holdout = _as_strict_bool_array(raw_holdout, "holdout_mask", n_markers)

    win_chrom, start_cm, end_cm = win
    win_mask = (chrom == win_chrom) & (cm >= start_cm) & (cm < end_cm)

    # Check phase-block continuity across EVERY phased column BEFORE joint filtering.
    phased_cols = tuple(i for i, k in enumerate(layout) if k == "P")
    top_blocks = _extract_top_level_phase_meta(data, "phase_blocks", people, phased_cols)
    top_breaks = _extract_top_level_phase_meta(data, "phase_breaks", people, phased_cols)

    all_verified = True
    for col in phased_cols:
        wrapper = raw_obs[col]
        assert isinstance(wrapper, PhasedDiploid)
        if wrapper.phase_blocks is not None and col in top_blocks:
            raise ValueError(
                f"phase_blocks supplied both on PhasedDiploid wrapper and in data for {people[col]!r}"
            )
        if wrapper.phase_breaks and col in top_breaks:
            raise ValueError(
                f"phase_breaks supplied both on PhasedDiploid wrapper and in data for {people[col]!r}"
            )
        col_blocks = wrapper.phase_blocks if wrapper.phase_blocks is not None else top_blocks.get(col)
        col_breaks = wrapper.phase_breaks if wrapper.phase_breaks else top_breaks.get(col, ())
        verified_col = _check_phase_continuity(
            people[col],
            y[:, col] >= 0,
            win_mask,
            bp,
            win,
            col_blocks,
            col_breaks,  # type: ignore[arg-type]
            n_markers,
        )
        all_verified = all_verified and verified_col

    for arr in (chrom, bp, cm, ones, zeros, y, win_mask):
        arr.setflags(write=False)

    digest = _compute_input_digest(layout, people, win, chrom, bp, cm, tv, ones, zeros, y, holdout)

    return ValidatedPhaseInput(
        layout=layout,
        people=people,
        phased_cols=phased_cols,
        window=win,
        chrom=chrom,
        bp=bp,
        cm=cm,
        tv=tv,
        ones=ones,
        zeros=zeros,
        y=y,
        p0_alleles=p0_alleles,
        holdout_mask=holdout,
        window_mask=win_mask,
        phase_blocks_verified=all_verified,
        input_sha256=digest,
    )
