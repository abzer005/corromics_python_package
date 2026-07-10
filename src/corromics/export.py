"""CSV and GraphML output functions."""

from __future__ import annotations

from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd


def write_csv(results: pd.DataFrame, path: str | Path) -> Path:
    """Write an association result table as CSV and return its path."""
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(output, index=False)
    return output


def _safe(value):
    if pd.isna(value):
        return None
    return value.item() if isinstance(value, np.generic) else value


def write_graphml(
    results: pd.DataFrame,
    path: str | Path,
    *,
    node_metadata: pd.DataFrame | None = None,
) -> Path:
    """Write association results as the app's directed multi-edge GraphML network.

    Optional ``node_metadata`` must be indexed by feature ID. Non-missing result
    columns are retained as edge attributes.
    """
    required = {"Feature", "Variable", "Estimate"}
    missing = required.difference(results.columns)
    if missing:
        raise ValueError(f"results are missing columns: {sorted(missing)}")
    # Match the web app: directed graph with support for multiple edges.
    graph = nx.MultiDiGraph()
    if node_metadata is not None:
        for node_id, row in node_metadata.iterrows():
            attributes = {}
            for key, raw in row.items():
                value = _safe(raw)
                if value is not None:
                    attributes[str(key)] = value
            graph.add_node(str(node_id), **attributes)
    edge_table = results.dropna(subset=["Estimate"]).copy()
    edge_table["Feature"] = edge_table["Feature"].astype(str)
    extracted = edge_table["Feature"].str.extract(r"(^\d+)", expand=False)
    edge_table["Feature"] = extracted.fillna(edge_table["Feature"])
    for _, row in edge_table.iterrows():
        source, target = str(row["Feature"]), str(row["Variable"])
        score = float(row["Estimate"])
        if source not in graph:
            graph.add_node(source, node_names=source)
        if target not in graph:
            graph.add_node(target, node_names=target)
        attributes = {
            "Correlation_Score": score,
            "Sign_Score": 1 if score > 0 else (-1 if score < 0 else 0),
            "Absolute_Correlation_Score": abs(score),
        }
        app_attributes = {
            "P-value": "P_Value",
            "BH-Corrected P-Value": "BH_Corrected_P_Value",
            "R2": "R2",
            "Method": "Method",
        }
        for source_name, output_name in app_attributes.items():
            if source_name in row.index:
                value = _safe(row[source_name])
                if value is not None:
                    attributes[output_name] = value
        graph.add_edge(source, target, key="primary", **attributes)
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    nx.write_graphml(graph, output)
    return output


def generate_graphml_corromics(
    node_table: pd.DataFrame,
    edge_table: pd.DataFrame,
    output_file: str | Path,
) -> Path:
    """App-compatible argument order for GraphML generation."""
    return write_graphml(edge_table, output_file, node_metadata=node_table)
