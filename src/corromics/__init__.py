"""Public interface for the minimal Corromics package."""

from .associations import distance_correlation_omics, sparcc_omics
from .core import (
    bin_by_flat_id,
    bin_by_taxonomic_level,
    create_target_decoy,
    generate_decoy,
    hierarchical_bin,
    pearson_omics,
    spearman_omics,
)
from .export import generate_graphml_corromics, write_csv, write_graphml
from .fdr import calculate_fdr, filter_by_score_cutoffs, target_decoy_fdr
from .joint import joint_rpca_omics

__all__ = [
    "hierarchical_bin",
    "bin_by_taxonomic_level",
    "bin_by_flat_id",
    "create_target_decoy",
    "generate_decoy",
    "pearson_omics",
    "spearman_omics",
    "distance_correlation_omics",
    "sparcc_omics",
    "joint_rpca_omics",
    "target_decoy_fdr",
    "calculate_fdr",
    "filter_by_score_cutoffs",
    "write_csv",
    "write_graphml",
    "generate_graphml_corromics",
]
__version__ = "0.1.0"
