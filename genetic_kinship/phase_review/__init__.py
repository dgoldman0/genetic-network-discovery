"""Experimental local boundary-vs-phase-switch and focal-copy orientation review.

Pure Python + NumPy subpackage (`genetic_kinship.phase_review`), requiring no
C++ compiler and carrying zero runtime dependency on `genetic_network`.
All outputs are review-only evidence summaries.
"""
from .evidence import (
    EMPIRICAL_COVERAGE_NOTE,
    STUDY40_CALIBRATION_PARAMS,
    STUDY40_REFERENCE_COMMIT,
    CoverageAudit,
    HeldOutAlleleReview,
    LocationEstimate,
    ModelViewSummary,
    OrientationTrack,
    PhaseReviewConfig,
    PhaseReviewResult,
    SensitivityEntry,
    hashed_positions,
    review_phase,
    study40_replay_config,
    thin_marker_indices,
)
from .model import CLASSES, HYPOTHESES, FactoredModel, factored_model
from .validate import (
    LAYOUTS,
    PhaseBreak,
    PhasedDiploid,
    SingleAllele,
    UnphasedDiploid,
    ValidatedPhaseInput,
    validate_review_input,
)

__all__ = [
    "CLASSES",
    "CoverageAudit",
    "EMPIRICAL_COVERAGE_NOTE",
    "FactoredModel",
    "HeldOutAlleleReview",
    "HYPOTHESES",
    "LAYOUTS",
    "LocationEstimate",
    "ModelViewSummary",
    "OrientationTrack",
    "PhaseBreak",
    "PhaseReviewConfig",
    "PhaseReviewResult",
    "PhasedDiploid",
    "STUDY40_CALIBRATION_PARAMS",
    "STUDY40_REFERENCE_COMMIT",
    "SensitivityEntry",
    "SingleAllele",
    "UnphasedDiploid",
    "ValidatedPhaseInput",
    "factored_model",
    "hashed_positions",
    "review_phase",
    "study40_replay_config",
    "thin_marker_indices",
    "validate_review_input",
]
