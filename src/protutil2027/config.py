"""Configuration dataclasses for ProtUtil2027 pipelines."""

from dataclasses import dataclass


@dataclass(frozen=True)
class PipelineConfig:
    """Thresholds and parameters controlling gene filtering and scoring."""

    stringent_cutoff: float = 0.0
    min_gene_total_weight: float = 0.001
    as_dominance_cutoff: float = 0.5
    di_color_threshold: float = 0.1
    weight_scale_factor: float = 1e6
