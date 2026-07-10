# Corromics Python package

This repository contains the reusable Python analysis layer for Corromics. It
is intended for notebooks, automated pipelines, batch processing, servers, and
HPC environments where the interactive Streamlit interface is not required.

- Python package: <https://github.com/abzer005/corromics_python_package>
- Main Corromics application: <https://github.com/abzer005/Corromics>
- Hosted web application: <https://corromics.gnps2.org/>

The package functions are designed to reproduce the corresponding web-app
calculations. High-level functions accept pandas DataFrames with samples as rows
and features as columns.

## Installation

Install the current package directly from GitHub:

```bash
pip install git+https://github.com/abzer005/corromics_python_package.git
```

Install a specific release for a reproducible pipeline:

```bash
pip install \
  git+https://github.com/abzer005/corromics_python_package.git@v0.1.0
```

Clone and install in editable mode for development:

```bash
git clone https://github.com/abzer005/corromics_python_package.git
cd corromics_python_package
pip install -e ".[notebook,test]"
```

Python 3.10 or newer is required. Python 3.11 is recommended when matching the
main Corromics application environment.

## Quick start

```python
import pandas as pd

from corromics import pearson_omics, write_csv, write_graphml

omics_1 = pd.read_csv("omics_1.csv", index_col="sample_id")
omics_2 = pd.read_csv("omics_2.csv", index_col="sample_id")

results = pearson_omics(omics_1, omics_2, fdr=None)

write_csv(results, "pearson_results.csv")
write_graphml(results, "pearson_network.graphml")
```

Association outputs use the web-app schema:

```text
Feature, Variable, Method, Estimate, P-value, BH-Corrected P-Value, R2
```

## Public API

```python
from corromics import (
    hierarchical_bin,
    bin_by_taxonomic_level,
    bin_by_flat_id,
    create_target_decoy,
    generate_decoy,
    pearson_omics,
    spearman_omics,
    distance_correlation_omics,
    sparcc_omics,
    joint_rpca_omics,
    target_decoy_fdr,
    calculate_fdr,
    filter_by_score_cutoffs,
    write_csv,
    write_graphml,
    generate_graphml_corromics,
)
```

### Association methods

| Function | Purpose | FDR option |
|---|---|---|
| `pearson_omics` | Pairwise linear cross-omics correlations | Optional BH threshold or `None` |
| `spearman_omics` | Pairwise rank-based cross-omics correlations | Optional BH threshold or `None` |
| `distance_correlation_omics` | Nonlinear, non-directional dependence scores | Use target-decoy helpers separately |
| `sparcc_omics` | Exploratory compositional correlations | Not available |
| `joint_rpca_omics` | Joint-RPCA loading-space associations | Not available |

SparCC and Joint-RPCA do not expose FDR filtering because the Corromics app does
not calculate calibrated p-values for those methods.

### Binning and target-decoy functions

- `hierarchical_bin` provides the package-oriented samples × features interface.
- `bin_by_taxonomic_level` reproduces the app-oriented features × samples
  hierarchical binning behavior.
- `bin_by_flat_id` reproduces app flat-ID binning.
- `create_target_decoy` accepts package-oriented omics tables.
- `generate_decoy` exposes the app-compatible features × samples permutation.
- `target_decoy_fdr` and `calculate_fdr` calculate the app-style cumulative FDR
  table from target and decoy score distributions.
- `filter_by_score_cutoffs` applies score cutoffs selected from the FDR curve.

### Output functions

- `write_csv(results, path)` writes an app-compatible result table.
- `write_graphml(results, path)` creates the directed multi-edge Corromics
  association network.
- `generate_graphml_corromics(node_table, edge_table, output_file)` provides the
  app-compatible argument order and optional node metadata.

## Complete target-decoy example

```python
from corromics import (
    create_target_decoy,
    distance_correlation_omics,
    filter_by_score_cutoffs,
    target_decoy_fdr,
    write_csv,
    write_graphml,
)

target, decoy = create_target_decoy(omics_1, omics_2, random_state=42)

target_results = distance_correlation_omics(*target)
decoy_results = distance_correlation_omics(*decoy)

fdr_curve = target_decoy_fdr(
    target_results,
    decoy_results,
    score_range=(0, 1),
    bin_size=0.01,
)

filtered = filter_by_score_cutoffs(
    target_results,
    negative_cutoff=-0.5,
    positive_cutoff=0.5,
)

write_csv(fdr_curve, "distance_target_decoy_fdr.csv")
write_csv(filtered, "distance_filtered_results.csv")
write_graphml(filtered, "distance_filtered_network.graphml")
```

## Jupyter notebooks

The repository contains two runnable examples.

### `01_minimal_corromics_workflow.ipynb`

Demonstrates the preliminary user workflow:

1. Load two omics files and shared metadata with pandas.
2. Align samples using the common sample identifier.
3. Apply basic prevalence filtering with ordinary Python.
4. Perform hierarchical binning with the Corromics package.
5. Apply TIC normalization and `log10(x + 1)` with ordinary Python.
6. Generate target and decoy tables.
7. Run Pearson correlation with FDR off and on.

Open it with:

```bash
jupyter notebook notebooks/01_minimal_corromics_workflow.ipynb
```

### `02_all_methods_and_exports.ipynb`

Demonstrates:

- Pearson correlation.
- Spearman correlation.
- Distance correlation.
- SparCC.
- Target-decoy FDR for distance correlation.
- CSV output for every method.
- GraphML network output for every method.
- Optional Joint-RPCA usage instructions.

Open it with:

```bash
jupyter notebook notebooks/02_all_methods_and_exports.ipynb
```

Both notebooks use the deterministic example files under `data/`.

## Repository contents

```text
data/                 Example omics tables, metadata, and hierarchy
notebooks/            Minimal and all-method Jupyter workflows
outputs/              Example CSV and GraphML results
src/corromics/         Installable package source
tests/                 Package behavior and export tests
CHANGELOG.md           Version history
LICENSE                BSD 3-Clause License
pyproject.toml         Package metadata and dependencies
```

## Optional Joint-RPCA dependency

Joint-RPCA follows the main application and requires Gemelli in a supported
Linux or WSL environment. Install the optional dependency set with:

```bash
pip install -e ".[joint-rpca]"
```

Native Windows Joint-RPCA is not supported. Pearson, Spearman, distance
correlation, SparCC, binning, FDR helpers, and exporters do not require Gemelli.

## Pipeline use

The package can be called from Jupyter, plain Python scripts, Snakemake,
Nextflow, scheduled jobs, and HPC workflows. For reproducibility:

- Pin a package tag or commit.
- Record the Python and dependency versions.
- Keep samples × features orientation consistent.
- Record filtering and transformation steps performed outside the package.
- Set and record `random_state` when generating decoys.
- Save both the result CSV and the analysis parameters.

## Development and testing

Install editable development dependencies:

```bash
pip install -e ".[notebook,test]"
```

Run the tests:

```bash
pytest
```

Build a wheel locally:

```bash
python -m pip install build
python -m build
```

The package is kept on GitHub and does not need to be published to PyPI.

## Upgrading

Upgrade an installation from the default branch:

```bash
pip install --upgrade --force-reinstall \
  git+https://github.com/abzer005/corromics_python_package.git
```

Update an editable clone:

```bash
git pull
pip install -e ".[notebook,test]"
```

## Versioning and compatibility

The package follows semantic versioning (`MAJOR.MINOR.PATCH`). Changes are
recorded in [CHANGELOG.md](CHANGELOG.md). The current version is `0.1.0`.

Use matching Corromics application and Python-package versions whenever
identical results are required. Differences in algorithms, defaults, dependency
versions, decoy randomization, or output schemas can change results. Record the
exact package tag or commit alongside each analysis.

## Citation

Until a dedicated Corromics publication or archived software DOI is available,
cite the package repository and exact version used:

> Functional Metabolomics Lab. Corromics Python package, version 0.1.0.
> <https://github.com/abzer005/corromics_python_package>

Also cite the original publication for each analysis method used. Method
references are provided on the main Corromics application homepage.

## License

The package is distributed under the [BSD 3-Clause License](LICENSE). Copyright
© 2025 Functional Metabolomics Lab.

## Contributors and contact

The package is maintained at
<https://github.com/abzer005/corromics_python_package> and developed alongside
the main Corromics application.

- Package issues: <https://github.com/abzer005/corromics_python_package/issues>
- Application issues: <https://github.com/abzer005/Corromics/issues>
- Functional Metabolomics Lab: <https://www.functional-metabolomics.com/>
- Contributions: open an issue or pull request in the relevant repository.
