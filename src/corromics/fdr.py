"""Target-decoy false-discovery helpers used by the web app."""

from __future__ import annotations

import numpy as np
import pandas as pd


def target_decoy_fdr(
    target: pd.DataFrame,
    decoy: pd.DataFrame,
    *,
    score_range: tuple[float, float] = (-1.0, 1.0),
    bin_size: float = 0.001,
) -> pd.DataFrame:
    """Return the app-style cumulative target-decoy FDR curve by score bin."""
    for name, table in (("target", target), ("decoy", decoy)):
        if "Estimate" not in table.columns:
            raise ValueError(f"{name} results need an 'Estimate' column")
    if bin_size <= 0:
        raise ValueError("bin_size must be positive")
    bins = np.arange(score_range[0], score_range[1] + bin_size, bin_size)
    target_counts, _ = np.histogram(pd.to_numeric(target["Estimate"], errors="coerce").dropna(), bins=bins)
    decoy_counts, _ = np.histogram(pd.to_numeric(decoy["Estimate"], errors="coerce").dropna(), bins=bins)
    result = pd.DataFrame(
        {
            "Range_min": bins[:-1],
            "Range_max": bins[1:],
            "Target_counts": target_counts,
            "Decoy_counts": decoy_counts,
        }
    )
    positive = result[result["Range_max"] >= 0].copy()
    negative = result[result["Range_max"] < 0].copy()
    pos_t = positive["Target_counts"][::-1].cumsum()[::-1]
    pos_d = positive["Decoy_counts"][::-1].cumsum()[::-1]
    neg_t = negative["Target_counts"].cumsum()
    neg_d = negative["Decoy_counts"].cumsum()
    positive["FDR"] = pos_d / (pos_t + pos_d + 1e-10)
    negative["FDR"] = neg_d / (neg_t + neg_d + 1e-10)
    return pd.concat([negative, positive]).reset_index(drop=True)


def filter_by_score_cutoffs(
    results: pd.DataFrame,
    *,
    negative_cutoff: float = -0.5,
    positive_cutoff: float = 0.5,
) -> pd.DataFrame:
    """Filter results using cutoffs selected from a target-decoy FDR curve."""
    return results[
        (results["Estimate"] <= negative_cutoff)
        | (results["Estimate"] >= positive_cutoff)
    ].reset_index(drop=True)


calculate_fdr = target_decoy_fdr
