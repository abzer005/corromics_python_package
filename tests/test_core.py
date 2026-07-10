import networkx as nx
import pandas as pd

from corromics import (
    create_target_decoy,
    distance_correlation_omics,
    hierarchical_bin,
    pearson_omics,
    sparcc_omics,
    spearman_omics,
    target_decoy_fdr,
    write_csv,
    write_graphml,
)


def test_minimal_workflow():
    samples = [f"S{i}" for i in range(1, 6)]
    left = pd.DataFrame({"M1": [1, 2, 3, 4, 5]}, index=samples)
    right = pd.DataFrame(
        {"B1": [2, 4, 6, 8, 10], "B2": [5, 4, 3, 2, 1]}, index=samples
    )
    hierarchy = pd.DataFrame(
        {"feature_id": ["B1", "B2"], "Family": ["F", "F"], "Genus": ["G", "G"]}
    )

    binned = hierarchical_bin(right, hierarchy, level="Genus")
    assert binned["F_G"].tolist() == [7, 8, 9, 10, 11]

    target, decoy = create_target_decoy(left, binned, random_state=1)
    assert target[0].index.equals(target[1].index)
    assert decoy[0].index.equals(decoy[1].index)

    results = pearson_omics(left, right, fdr=None)
    assert len(results) == 2
    assert set(results.columns) >= {"Estimate", "P-value", "BH-Corrected P-Value"}


def test_all_methods_and_exports(tmp_path):
    samples = [f"S{i}" for i in range(1, 7)]
    left = pd.DataFrame(
        {"M1": [1, 2, 4, 5, 7, 9], "M2": [9, 8, 7, 5, 3, 2]}, index=samples
    )
    right = pd.DataFrame(
        {"B1": [2, 3, 5, 8, 9, 12], "B2": [12, 10, 8, 7, 4, 1]}, index=samples
    )

    spearman = spearman_omics(left, right)
    distance = distance_correlation_omics(left, right)
    sparcc = sparcc_omics(left, right)
    assert len(spearman) == len(distance) == len(sparcc) == 4
    assert 0 <= distance.loc[0, "Estimate"] <= 1

    (_, _), decoy = create_target_decoy(left, right, random_state=2)
    decoy_results = distance_correlation_omics(*decoy)
    fdr_curve = target_decoy_fdr(distance, decoy_results, score_range=(0, 1), bin_size=0.1)
    assert "FDR" in fdr_curve

    csv_path = write_csv(spearman, tmp_path / "results.csv")
    graphml_path = write_graphml(spearman, tmp_path / "network.graphml")
    assert pd.read_csv(csv_path).shape[0] == 4
    assert nx.read_graphml(graphml_path).number_of_edges() == 4
