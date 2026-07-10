"""Association methods adapted from the Corromics web application."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from .core import _align_samples


def _distance_correlation_1d(x: np.ndarray, y: np.ndarray) -> float:
    a = np.abs(x[:, None] - x[None, :])
    b = np.abs(y[:, None] - y[None, :])
    A = a - a.mean(axis=0)[None, :] - a.mean(axis=1)[:, None] + a.mean()
    B = b - b.mean(axis=0)[None, :] - b.mean(axis=1)[:, None] + b.mean()
    dcov2 = float(np.mean(A * B))
    dvarx = float(np.mean(A * A))
    dvary = float(np.mean(B * B))
    if dvarx <= 0 or dvary <= 0:
        return 0.0
    return float(np.sqrt(dcov2) / np.sqrt(np.sqrt(dvarx * dvary)))


def distance_correlation_omics(
    omics_1: pd.DataFrame,
    omics_2: pd.DataFrame,
    *,
    min_samples: int = 3,
) -> pd.DataFrame:
    """Calculate non-negative distance correlation for all cross-omics pairs.

    This deliberately has no ``fdr`` parameter. The web app estimates distance
    correlation FDR separately from target and decoy score distributions.
    """
    if min_samples < 3:
        raise ValueError("min_samples must be at least 3")
    left, right = _align_samples(omics_1, omics_2)
    rows = []
    for feature_1 in left.columns:
        for feature_2 in right.columns:
            pair = pd.concat([left[feature_1], right[feature_2]], axis=1).dropna()
            # The app omits constant, non-finite, and undersampled pairs.
            if len(pair) >= min_samples and pair.iloc[:, 0].nunique() >= 2 and pair.iloc[:, 1].nunique() >= 2:
                score = _distance_correlation_1d(
                    pair.iloc[:, 0].to_numpy(float), pair.iloc[:, 1].to_numpy(float)
                )
                rows.append(
                    {
                        "Feature": feature_1,
                        "Variable": feature_2,
                        "Estimate": score,
                        "P-value": np.nan,
                        "BH-Corrected P-Value": np.nan,
                        "Method": "distance_correlation",
                        "R2": np.nan,
                    }
                )
    return pd.DataFrame(
        rows,
        columns=["Feature", "Variable", "Estimate", "P-value", "BH-Corrected P-Value", "Method", "R2"],
    )


def _load_sparcc():
    script = Path(__file__).parent / "vendor" / "sparcc3" / "SparCC.py"
    vendor_dir = str(script.parent)
    if vendor_dir not in sys.path:
        sys.path.insert(0, vendor_dir)
    spec = importlib.util.spec_from_file_location("corromics_vendored_sparcc", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def sparcc_omics(
    omics_1: pd.DataFrame,
    omics_2: pd.DataFrame,
    *,
    iterations: int = 1,
) -> pd.DataFrame:
    """Calculate exploratory cross-omics SparCC estimates.

    Inputs must be non-negative count/compositional data. Matching the web app,
    this has no p-value or FDR option.
    """
    if not isinstance(iterations, int) or iterations < 1:
        raise ValueError("iterations must be a positive integer")
    left, right = _align_samples(omics_1, omics_2)
    if (left < 0).any().any() or (right < 0).any().any():
        raise ValueError("SparCC inputs cannot contain negative values")
    if left.isna().any().any() or right.isna().any().any():
        raise ValueError("SparCC inputs cannot contain missing values")
    if set(map(str, left.columns)) & set(map(str, right.columns)):
        raise ValueError("SparCC requires unique feature names across both tables")
    if left.shape[1] + right.shape[1] < 4:
        raise ValueError("SparCC requires at least 4 combined features")

    combined = pd.concat([left, right], axis=1)
    module = _load_sparcc()
    corr_values, _ = module.main(
        combined, method="SparCC", iter=iterations, oprint=False
    )
    labels = combined.columns.astype(str)
    corr = pd.DataFrame(corr_values, index=labels, columns=labels)
    rows = [
        {
            "Feature": str(feature_1),
            "Variable": str(feature_2),
            "Method": "sparcc",
            "Estimate": float(corr.loc[str(feature_1), str(feature_2)]),
            "P-value": np.nan,
            "BH-Corrected P-Value": np.nan,
            "R2": np.nan,
        }
        for feature_2 in right.columns
        for feature_1 in left.columns
    ]
    output = pd.DataFrame(rows)
    return output[
        ["Feature", "Variable", "Method", "Estimate", "P-value", "BH-Corrected P-Value", "R2"]
    ].reset_index(drop=True)
