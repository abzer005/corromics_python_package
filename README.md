# Corromics minimal package demo

This prototype separates reusable cross-omics analysis from the Streamlit app.

## Run the example

From this directory:

```bash
python -m pip install -e ".[notebook,test]"
jupyter notebook notebooks/01_minimal_corromics_workflow.ipynb
```

The bundled data contain 10 samples, 8 metabolites, 8 bacterial strains, sample
metadata, and a small bacterial hierarchy. Tables use samples as rows and
features as columns.

High-level package functions accept samples x features tables but reproduce the
web app calculations internally. Association outputs use the app's columns:
`Feature`, `Variable`, `Method`, `Estimate`, `P-value`,
`BH-Corrected P-Value`, and `R2`.

## Public API

```python
from corromics import (
    hierarchical_bin,
    create_target_decoy,
    pearson_omics,
    spearman_omics,
    distance_correlation_omics,
    sparcc_omics,
    joint_rpca_omics,
    target_decoy_fdr,
    write_csv,
    write_graphml,
)
```

- `hierarchical_bin`: aggregate features using feature-level hierarchy metadata.
- `create_target_decoy`: preserve the target sample alignment and produce a
  reproducible decoy using the app's within-sample, across-feature permutation.
- `pearson_omics`: calculate all cross-omics Pearson correlations. Pass
  `fdr=None` for all results or, for example, `fdr=0.05` for Benjamini-Hochberg
  filtering.
- `spearman_omics`: rank-based correlations with the same optional BH FDR.
- `distance_correlation_omics`: non-linear, non-directional association scores.
- `sparcc_omics`: exploratory compositional correlations; no p-values or FDR.
- `joint_rpca_omics`: optional Gemelli loading-space associations; no FDR.
- `target_decoy_fdr`: app-style empirical FDR curve for target/decoy results.
- `write_csv` and `write_graphml`: save any result table for downstream use.

The package also exposes app-compatible lower-level names:
`bin_by_taxonomic_level`, `bin_by_flat_id`, `generate_decoy`, `calculate_fdr`,
and `generate_graphml_corromics`.

See `notebooks/02_all_methods_and_exports.ipynb` for all methods and exports.

Joint-RPCA follows the web app and requires Gemelli in Linux/WSL. Install that
optional environment with `pip install -e ".[joint-rpca]"`; the other methods do
not require Gemelli.
