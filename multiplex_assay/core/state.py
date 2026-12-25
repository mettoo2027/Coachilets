from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class AssayType(str, Enum):
    QPCR_TAQMAN = "qpcr_taqman"
    SYBR_GREEN = "sybr_green"
    MULTIPLEX_GEL = "multiplex_gel"


@dataclass
class WarningEntry:
    stage: str
    code: str
    message: str
    is_relaxation: bool = False
    details: dict[str, Any] = field(default_factory=dict)


@dataclass
class SequenceRecord:
    record_id: str
    target: str
    sequence: str
    is_ref: bool = False
    n_fraction: float = 0.0


@dataclass
class AlignmentResult:
    target: str
    aligned_records: list[tuple[str, str]]
    consensus: str
    conservation_scores: list[float]
    entropy_bits: list[float]
    aligner_name: str = "builtin"


@dataclass
class ConservedRegion:
    target: str
    start: int
    end: int
    length: int
    mean_conservation: float
    mean_entropy: float


@dataclass
class OligoCandidate:
    role: str
    target: str
    region_start: int
    region_end: int
    start: int
    end: int
    sequence: str
    length: int
    tm_c: float
    gc_pct: float
    dg_3prime_kcal: float
    dg_hairpin_kcal: float
    quality_score: float
    flags: list[str] = field(default_factory=list)


@dataclass
class AmpliconCandidateSet:
    target: str
    forward: OligoCandidate
    reverse: OligoCandidate
    probe: OligoCandidate | None
    amplicon_len: int
    tm_delta_c: float
    pair_score: float
    risk_level: str = "LOW"
    specificity_notes: list[str] = field(default_factory=list)


@dataclass
class MultiplexSet:
    targets: list[str]
    sets_by_target: dict[str, AmpliconCandidateSet]
    tm_spread_c: float
    cross_dimer_penalty: float
    amplicon_spacing_score: float
    total_score: float
    notes: list[str] = field(default_factory=list)


@dataclass
class TubeAssignment:
    tube_id: str
    assignments: list[dict[str, Any]]
    internal_control: dict[str, Any]
    recommended_protocol: dict[str, Any]


@dataclass
class Request:
    assay_type: AssayType
    targets: list[str]
    raw_fasta: str | None = None
    offline_only: bool = True
    allow_relaxation: bool = True
    max_p5_retries: int = 2
    max_n_fraction: float = 0.05
    tube_capacity: int = 3
    channels: list[str] = field(default_factory=lambda: ["FAM", "HEX", "ROX", "CY5"])
    internal_control_channel: str = "CY5"
    internal_control_id: str = "INTERNAL_CONTROL"
    panel_name: str = "GENERIC_MULTIPLEX_PANEL"


@dataclass
class ProjectState:
    request: Request
    run_id: str
    normalized_targets: list[str] = field(default_factory=list)
    sequences: dict[str, list[SequenceRecord]] = field(default_factory=dict)
    alignments: dict[str, AlignmentResult] = field(default_factory=dict)
    regions: dict[str, list[ConservedRegion]] = field(default_factory=dict)
    candidates: dict[str, list[AmpliconCandidateSet]] = field(default_factory=dict)
    best_sets: list[MultiplexSet] = field(default_factory=list)
    tubes: list[TubeAssignment] = field(default_factory=list)
    reports: dict[str, str] = field(default_factory=dict)
    warnings: list[WarningEntry] = field(default_factory=list)
    completed_stages: list[str] = field(default_factory=list)
    p5_attempt: int = 0
    p5_relax_factor: float = 1.0
    relaxation_count: int = 0

    def add_warning(
        self,
        stage: str,
        code: str,
        message: str,
        *,
        is_relaxation: bool = False,
        details: dict[str, Any] | None = None,
    ) -> None:
        self.warnings.append(
            WarningEntry(
                stage=stage,
                code=code,
                message=message,
                is_relaxation=is_relaxation,
                details=details or {},
            )
        )
        if is_relaxation:
            self.relaxation_count += 1
