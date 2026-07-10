"""Small, dataframe-oriented cross-omics analysis functions."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


def _validate_omics(table: pd.DataFrame, name: str) -> pd.DataFrame:
    if not isinstance(table, pd.DataFrame):
        raise TypeError(f"{name} must be a pandas DataFrame")
    if table.empty:
        raise ValueError(f"{name} must not be empty")
    if table.index.has_duplicates:
        raise ValueError(f"{name} sample index contains duplicates")
    numeric = table.apply(pd.to_numeric, errors="coerce")
    if numeric.isna().all(axis=None):
        raise ValueError(f"{name} does not contain numeric measurements")
    return numeric


def _align_samples(
    omics_1: pd.DataFrame, omics_2: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    left = _validate_omics(omics_1, "omics_1")
    right = _validate_omics(omics_2, "omics_2")
    common = left.index[left.index.isin(right.index)]
    if len(common) < 3:
        raise ValueError("omics tables need at least 3 samples with matching IDs")
    return left.loc[common], right.loc[common]


def hierarchical_bin(
    omics: pd.DataFrame,
    hierarchy: pd.DataFrame,
    *,
    level: str,
    feature_id_column: str = "feature_id",
    unclassified: str = "Unclassified",
) -> pd.DataFrame:
    """Sum feature columns belonging to the same hierarchy label.

    Input orientation is samples x features. ``hierarchy`` must contain one row
    per feature and columns named by ``feature_id_column`` and ``level``.
    """
    values = _validate_omics(omics, "omics")
    required = {feature_id_column, level}
    missing = required.difference(hierarchy.columns)
    if missing:
        raise ValueError(f"hierarchy is missing columns: {sorted(missing)}")

    mapping = hierarchy[[feature_id_column, level]].copy()
    mapping[feature_id_column] = mapping[feature_id_column].astype(str)
    mapping[level] = mapping[level].fillna(unclassified).astype(str)
    if mapping[feature_id_column].duplicated().any():
        raise ValueError("hierarchy contains duplicate feature IDs")

    hierarchy_levels = [column for column in hierarchy.columns if column != feature_id_column]
    level_index = hierarchy_levels.index(level)
    levels_to_join = hierarchy_levels[: level_index + 1]
    full_mapping = hierarchy[[feature_id_column, *levels_to_join]].copy()
    full_mapping[feature_id_column] = full_mapping[feature_id_column].astype(str)
    full_mapping = full_mapping.dropna(subset=levels_to_join)
    labels = full_mapping.set_index(feature_id_column)[levels_to_join].astype(str).agg("_".join, axis=1)
    selected = [column for column in values.columns if str(column) in labels.index]
    if not selected:
        raise ValueError("no omics columns match hierarchy feature IDs")

    bins = pd.Series({column: labels.loc[str(column)] for column in selected})
    return values[selected].T.groupby(bins, sort=False).sum().T


def bin_by_taxonomic_level(
    table: pd.DataFrame,
    taxonomic_level: str,
    taxonomic_order: list[str] | tuple[str, ...],
) -> pd.DataFrame:
    """App-compatible hierarchical binning for a features x samples table.

    This is the Streamlit app algorithm without session-state dependencies.
    Taxonomy columns must be embedded in ``table`` and listed in hierarchy order.
    """
    taxonomic_order = list(taxonomic_order)
    if taxonomic_level not in taxonomic_order:
        raise ValueError(
            f"Invalid taxonomic level: {taxonomic_level}. Must be one of {taxonomic_order}."
        )
    frame = table.copy()
    level_index = taxonomic_order.index(taxonomic_level)
    levels = taxonomic_order[: level_index + 1]
    frame = frame.dropna(subset=levels)
    group_column = "_".join(levels)
    frame[group_column] = frame[levels].astype(str).agg("_".join, axis=1)
    numeric_columns = frame.select_dtypes(include="number").columns
    binned = frame.groupby(group_column)[numeric_columns].sum().reset_index()
    binned["Overall_sum"] = binned[numeric_columns].sum(axis=1)
    binned.reset_index(inplace=True)
    binned.set_index(group_column, inplace=True)
    return binned


def bin_by_flat_id(table: pd.DataFrame) -> pd.DataFrame:
    """App-compatible flat-ID binning for a features x samples table."""
    clean = table.dropna(how="all").dropna(axis=1, how="all")
    numeric = clean.select_dtypes(include="number").copy()
    numeric["Overall_sum"] = numeric.sum(axis=1)
    return numeric


def generate_decoy(
    table_features_by_samples: pd.DataFrame,
    *,
    random_state: int | None = 42,
) -> pd.DataFrame:
    """App-compatible decoy: permute each sample column across features."""
    rng = np.random.RandomState(random_state)
    decoy = table_features_by_samples.copy()
    for column in decoy.columns:
        decoy[column] = rng.permutation(decoy[column].values)
    return decoy


def create_target_decoy(
    omics_1: pd.DataFrame,
    omics_2: pd.DataFrame,
    *,
    random_state: int | None = 42,
) -> tuple[tuple[pd.DataFrame, pd.DataFrame], tuple[pd.DataFrame, pd.DataFrame]]:
    """Return aligned target tables and an app-compatible omics-2 decoy pair."""
    left, right = _align_samples(omics_1, omics_2)
    # This matches the app's generate_decoy(gen_ft): gen_ft is features x
    # samples and each sample column is independently permuted across features.
    decoy_right = generate_decoy(right.T, random_state=random_state).T
    return (left.copy(), right.copy()), (left.copy(), decoy_right)


def _bh_adjust(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    ranked = p_values[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    output = np.empty_like(adjusted)
    output[order] = np.clip(adjusted, 0, 1)
    return output


def _correlate_omics(
    omics_1: pd.DataFrame,
    omics_2: pd.DataFrame,
    *,
    method: str,
    fdr: float | None = None,
    min_samples: int = 3,
) -> pd.DataFrame:
    """Internal pairwise Pearson/Spearman implementation."""
    if min_samples < 3:
        raise ValueError("min_samples must be at least 3")
    if fdr is not None and (not isinstance(fdr, (int, float)) or not 0 < fdr <= 1):
        raise ValueError("fdr must be None or a number in (0, 1]")

    left, right = _align_samples(omics_1, omics_2)
    corr_func = pearsonr if method == "pearson" else spearmanr
    rows: list[dict[str, object]] = []
    # The app processes one second-omics feature at a time and performs BH
    # correction across all first-omics features within that feature.
    for feature_2 in right.columns:
        feature_rows: list[dict[str, object]] = []
        for feature_1 in left.columns:
            pair = pd.concat([left[feature_1], right[feature_2]], axis=1).dropna()
            if len(pair) < min_samples or pair.iloc[:, 0].nunique() < 2 or pair.iloc[:, 1].nunique() < 2:
                correlation, p_value = np.nan, np.nan
            else:
                correlation, p_value = corr_func(pair.iloc[:, 0], pair.iloc[:, 1])
            feature_rows.append(
                {
                    "Feature": feature_1,
                    "Variable": feature_2,
                    "Method": method,
                    "Estimate": correlation,
                    "P-value": p_value,
                    "R2": correlation ** 2,
                }
            )
        block = pd.DataFrame(feature_rows)
        block["BH-Corrected P-Value"] = np.nan
        valid = block["P-value"].notna()
        if valid.any():
            block.loc[valid, "BH-Corrected P-Value"] = _bh_adjust(
                block.loc[valid, "P-value"].to_numpy()
            )
        rows.extend(block.to_dict("records"))

    results = pd.DataFrame(rows)[
        ["Feature", "Variable", "Method", "Estimate", "P-value", "BH-Corrected P-Value", "R2"]
    ]
    if fdr is not None:
        results = results[results["BH-Corrected P-Value"] <= fdr]
    results["P-value"] = results["P-value"].apply(
        lambda value: f"{value:.2e}" if pd.notnull(value) else np.nan
    )
    results["BH-Corrected P-Value"] = results["BH-Corrected P-Value"].apply(
        lambda value: f"{value:.2e}" if pd.notnull(value) else np.nan
    )
    return results.reset_index(drop=True)


def pearson_omics(
    omics_1: pd.DataFrame,
    omics_2: pd.DataFrame,
    *,
    fdr: float | None = None,
    min_samples: int = 3,
) -> pd.DataFrame:
    """Calculate all cross-omics Pearson correlations with optional BH FDR."""
    return _correlate_omics(
        omics_1, omics_2, method="pearson", fdr=fdr, min_samples=min_samples
    )


def spearman_omics(
    omics_1: pd.DataFrame,
    omics_2: pd.DataFrame,
    *,
    fdr: float | None = None,
    min_samples: int = 3,
) -> pd.DataFrame:
    """Calculate all cross-omics Spearman correlations with optional BH FDR."""
    return _correlate_omics(
        omics_1, omics_2, method="spearman", fdr=fdr, min_samples=min_samples
    )
