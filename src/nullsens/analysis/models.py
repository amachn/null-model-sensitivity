# src/nullsens/analysis/models.py
# - defines the data classes that will manage requests and results

# libraries
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


def _serialize_value(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value.resolve())

    if isinstance(value, dict):
        return {key: _serialize_value(item) for key, item in value.items()}

    if isinstance(value, list):
        return [_serialize_value(item) for item in value]

    return value


@dataclass
class ChromatinConfig:
    enabled: bool = False
    padding: int = 0
    label_col: str | None = None
    priority: list[str] | None = None
    strict: bool = False


@dataclass
class GCConfig:
    enabled: bool = False
    tolerance: float = 0.02
    flank: int = 0
    max_n: float = 0.1


@dataclass
class MappabilityConfig:
    enabled: bool = False
    threshold: float | None = None
    tolerance: float = 0.05

    # False -> reference contains forbidden/excluded regions
    # True -> reference contains allowed workspace; its complement becomes the forbidden mask
    inclusion_workspace: bool = False


@dataclass
class NullConfig:
    chromatin: ChromatinConfig = field(default_factory=ChromatinConfig)
    gc: GCConfig = field(default_factory=GCConfig)
    mappability: MappabilityConfig = field(default_factory=MappabilityConfig)


@dataclass
class ReferenceFiles:
    chromatin: Path | None = None
    mappability: Path | None = None


@dataclass
class AnalysisRequest:
    regions_a: Path
    regions_b: Path
    genome: str

    cores: int = 1
    permutations: int = 1000
    max_attempts: int = 10000
    seed: int | None = None
    diagnostics: bool = False

    null: NullConfig = field(default_factory=NullConfig)
    references: ReferenceFiles = field(default_factory=ReferenceFiles)

    def to_dict(self) -> dict[str, Any]:
        return _serialize_value(asdict(self))


@dataclass
class AnalysisResult:
    n_peaks: int
    observed: float
    permutation_values: list[float | None]

    null_mean: float | None
    null_sd: float | None

    log2_fold_change: float | None
    z_score: float | None
    p_value: float | None

    runtime_seconds: float

    @property
    def runtime_minutes(self) -> float:
        return self.runtime_seconds / 60.0


@dataclass(frozen=True)
class FactorialCondition:
    label: str
    mappability: bool
    gc: bool
    chromatin: bool


@dataclass
class FactorialRunResult:
    condition: FactorialCondition
    result: AnalysisResult | None = None
    error: str | None = None

    @property
    def succeeded(self) -> bool:
        return self.result is not None


@dataclass
class FactorialResult:
    runs: list[FactorialRunResult]

    @property
    def successful_runs(self) -> list[FactorialRunResult]:
        return [run for run in self.runs if run.succeeded]

    @property
    def failed_runs(self) -> list[FactorialRunResult]:
        return [run for run in self.runs if not run.succeeded]

    @property
    def runtime_seconds(self) -> float:
        return sum(
            run.result.runtime_seconds
            for run in self.successful_runs
            if run.result is not None
        )

    @property
    def runtime_minutes(self) -> float:
        return self.runtime_seconds / 60.0
