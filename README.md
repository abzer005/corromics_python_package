# Corromics

Corromics is available as a hosted Streamlit application, a locally installed
application, a Docker container, a Windows installer, and a Python package for
notebooks and automated pipelines.

- Hosted app: <https://corromics.gnps2.org/>
- Application source: <https://github.com/Functional-Metabolomics-Lab/Corromics>
- Python package source: <https://github.com/abzer005/corromics_python_package>
- Windows installer: <https://www.functional-metabolomics.com/resources>

## Choose how to run Corromics

| Platform or use case | Recommended route | Alternative |
|---|---|---|
| Windows, full Linux-compatible workflow | WSL2 | Docker Desktop |
| Windows, standard workflow | Windows installer | WSL2 or Docker Desktop |
| Linux | Git clone | Docker |
| macOS | Git clone | Docker Desktop |
| Small datasets on any OS | Hosted web app | — |
| Notebooks, pipelines, servers, or HPC | Python package | Editable Git clone |

## Run the application from a Git clone

Python 3.11 is recommended because it matches the application and Windows build.

```bash
git clone https://github.com/Functional-Metabolomics-Lab/Corromics.git
cd Corromics
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
streamlit run Home.py
```

Open <http://localhost:8501>. Stop the application with `Ctrl+C`.

## Run with Docker

Install Docker Desktop on Windows or macOS, or Docker Engine with the Compose
plugin on Linux. On Windows, enable Docker Desktop's WSL2 backend.

```bash
git clone https://github.com/Functional-Metabolomics-Lab/Corromics.git
cd Corromics
docker build -t corromics .
docker run --rm \
  -p 5000:5000 \
  -e ENVIRONMENT_MODE=local \
  -v "$(pwd)/logs:/app/logs" \
  corromics
```

Open <http://localhost:5000>. Stop the container with `Ctrl+C`.

To run in the background:

```bash
docker run -d \
  --name corromics \
  -p 5000:5000 \
  -e ENVIRONMENT_MODE=local \
  -v "$(pwd)/logs:/app/logs" \
  corromics
```

Stop and remove the background container:

```bash
docker stop corromics
docker rm corromics
```

## Run on Windows with WSL2

Open PowerShell as Administrator:

```powershell
wsl --install -d Ubuntu
```

Restart Windows if requested. Open Ubuntu and create the requested Linux user.
Then run:

```bash
sudo apt update
sudo apt upgrade -y
sudo apt install -y git
cd ~
git clone https://github.com/Functional-Metabolomics-Lab/Corromics.git
cd Corromics
bash WSL_Joint_RPCA/setup_wsl_joint_rpca.sh
conda activate corromics-main
streamlit run Home.py --server.port 5000 --server.address 127.0.0.1
```

Open <http://localhost:5000> in the Windows browser. Keep the repository under
the WSL home directory, such as `~/Corromics`, rather than `/mnt/c/...`; this is
normally faster and avoids cross-filesystem permission problems.

## Windows installer

Download the installer from the
[Functional Metabolomics Lab resources page](https://www.functional-metabolomics.com/resources),
run it, and launch Corromics from the installed shortcut. The native Windows
build supports the standard workflow but excludes Joint-RPCA/Gemelli. Use WSL2
when Joint-RPCA is required.

## Hosted web application

For smaller datasets, open <https://corromics.gnps2.org/>. Hosted mode limits a
run to fewer than 1,000,000 cross-omics correlations. Use a local installation,
Docker, or WSL for larger analyses.

## Use the Python package in a pipeline

Install directly from GitHub:

```bash
pip install git+https://github.com/abzer005/corromics_python_package.git
```

For development:

```bash
git clone https://github.com/abzer005/corromics_python_package.git
cd corromics_python_package
pip install -e ".[notebook,test]"
```

Example:

```python
from corromics import pearson_omics, write_csv, write_graphml

results = pearson_omics(omics_1, omics_2, fdr=None)
write_csv(results, "pearson_results.csv")
write_graphml(results, "pearson_network.graphml")
```

The package is intended for Jupyter notebooks, repeatable batch processing,
Snakemake or Nextflow workflows, servers, HPC environments, and other cases
where the interactive Streamlit interface is not needed.

High-level package functions accept samples × features tables and reproduce the
web-app calculations internally. Outputs use the app schema: `Feature`,
`Variable`, `Method`, `Estimate`, `P-value`, `BH-Corrected P-Value`, and `R2`.

## Method availability

| Method or feature | Hosted web | Docker | WSL/Linux | Windows installer | Python package |
|---|---:|---:|---:|---:|---:|
| Hierarchical binning | Yes | Yes | Yes | Yes | Yes |
| Pearson | Yes | Yes | Yes | Yes | Yes |
| Spearman | Yes | Yes | Yes | Yes | Yes |
| Distance correlation | Yes | Yes | Yes | Yes | Yes |
| SparCC | Yes, subject to limits | Yes | Yes | Yes | Yes |
| Joint-RPCA | If Gemelli backend is configured | If Gemelli backend is configured | Yes, after Gemelli setup | No | Linux/WSL with optional Gemelli environment |
| Target-decoy FDR | Pearson, Spearman, and distance correlation | Same | Same | Same | Same helper functions |
| CSV output | Yes | Yes | Yes | Yes | Yes |
| GraphML output | Yes | Yes | Yes | Yes | Yes |

SparCC and Joint-RPCA do not expose FDR filtering because the application does
not provide calibrated p-values for those methods.

## Hardware and memory recommendations

These are operational guidelines rather than strict requirements:

| Workload | CPU | RAM | Notes |
|---|---:|---:|---|
| Hosted/small analysis | Browser only | Browser only | Server limits still apply |
| Small local analysis | 2–4 cores | 8 GB | Suitable for exploratory runs |
| Medium local analysis | 4–8 cores | 16 GB | Recommended general-purpose configuration |
| Large local analysis | 8+ cores | 32 GB or more | Filter features before correlation |
| SparCC or Joint-RPCA | 8+ cores | 32 GB or more | Memory use grows rapidly with feature count |

The supplied Docker deployment uses an 8 GB memory limit. When using Docker
Desktop, allocate at least 8 GB to Docker for normal runs and more for large
SparCC or Joint-RPCA analyses. The host operating system also needs free memory.

## Large-dataset limits

The number of cross-omics pairs is approximately:

```text
number of omics-1 features × number of binned omics-2 features
```

- Hosted/restricted mode blocks runs at 1,000,000 correlations.
- Local mode blocks runs at 10,000,000 correlations to reduce crash risk.
- Restricted-mode SparCC is blocked above 1,500 combined features.
- Local SparCC begins warning above 2,500 combined features.
- SparCC can also be warned or blocked earlier when estimated memory pressure is
  high or when more iterations are requested.

For large data, filter low-prevalence or low-variance features, use a meaningful
hierarchical binning level, reduce SparCC iterations during exploration, and
monitor available RAM. Split exploratory analyses when the full feature product
approaches the local limit.

## Troubleshooting

### Port already in use

Select another Streamlit port:

```bash
streamlit run Home.py --server.port 8502
```

For Docker, map a different host port while keeping container port 5000:

```bash
docker run --rm -p 8502:5000 -e ENVIRONMENT_MODE=local corromics
```

Then open <http://localhost:8502>.

### Docker exits or is killed

- Increase Docker Desktop's memory allocation.
- Confirm available disk space with `docker system df`.
- Reduce the number of features or SparCC iterations.
- Inspect logs with `docker logs corromics` for a background container.
- Rebuild after dependency changes with `docker build --no-cache -t corromics .`.

### WSL problems

- Confirm WSL is active with `wsl --status` in PowerShell.
- Update WSL with `wsl --update`.
- Store the repository under `~/Corromics`, not `/mnt/c/...`.
- Rerun `bash WSL_Joint_RPCA/setup_wsl_joint_rpca.sh` if the Gemelli environment
  is missing.
- Confirm the environment with `conda activate corromics-main` before launch.
- If localhost forwarding fails, restart WSL with `wsl --shutdown`, reopen
  Ubuntu, and launch Corromics again.

### Python or package installation errors

- Confirm Python with `python --version`; the application baseline is Python
  3.11.
- Use `python -m pip` so packages install into the active interpreter.
- Create a fresh virtual environment rather than installing into system Python.
- Upgrade packaging tools with `python -m pip install --upgrade pip setuptools wheel`.
- On Linux, install `python3-venv` if virtual-environment creation fails.
- Joint-RPCA dependency failures on native Windows are expected; use WSL/Linux.

## Upgrading

Update a cloned application:

```bash
cd Corromics
git pull
source .venv/bin/activate
pip install -r requirements.txt
```

Update and rebuild Docker:

```bash
cd Corromics
git pull
docker build --no-cache -t corromics .
```

Update the package installed from GitHub:

```bash
pip install --upgrade --force-reinstall \
  git+https://github.com/abzer005/corromics_python_package.git
```

For reproducible pipelines, install an exact tag or commit instead of the moving
default branch:

```bash
pip install \
  git+https://github.com/abzer005/corromics_python_package.git@v0.1.0
```

## Versioning and changelog

The Python package follows semantic versioning (`MAJOR.MINOR.PATCH`). Releases
should be tagged in GitHub, and user-visible changes should be recorded in
[CHANGELOG.md](CHANGELOG.md). The current package version is `0.1.0`.

**Version compatibility:** use matching Corromics application and Python-package
versions whenever identical results are required. Differences in algorithms,
defaults, dependency versions, decoy randomization, or output schemas can change
results between releases.

## Privacy statement for the hosted app

The hosted application processes uploaded data on a remote Corromics/GNPS
server. Do not upload identifiable, confidential, regulated, or otherwise
sensitive data unless your institution permits that processing and the hosting
service's current privacy terms meet your requirements. For sensitive datasets,
use a local Git clone, WSL, Docker, or the Python package so the data remain in
an environment you control. Browser closure should not be treated as proof of
secure deletion; contact the hosting operator when formal retention guarantees
are required.

## Citation

Until a dedicated Corromics publication or archived software DOI is available,
cite the software repository and the exact version used:

> Functional Metabolomics Lab. Corromics, version 0.1.0. 2026.
> <https://github.com/Functional-Metabolomics-Lab/Corromics>

Also cite the original publication for any method used, particularly SparCC and
Gemelli/Joint-RPCA. Method references are listed on the Corromics application
homepage.

## License

Corromics is distributed under the [BSD 3-Clause License](LICENSE). Copyright
© 2025 Functional Metabolomics Lab.

## Contributors and contact

Corromics is developed by contributors at the
[Functional Metabolomics Lab](https://github.com/Functional-Metabolomics-Lab).
The Python package repository is maintained at
<https://github.com/abzer005/corromics_python_package>.

- Questions, bug reports, and feature requests:
  <https://github.com/Functional-Metabolomics-Lab/Corromics/issues>
- Lab website: <https://www.functional-metabolomics.com/>
- Contributions: open an issue or pull request in the relevant repository.

## Package examples

- `notebooks/01_minimal_corromics_workflow.ipynb`
- `notebooks/02_all_methods_and_exports.ipynb`
- `outputs/` contains example CSV and GraphML files.
