# KinaRank installation guide

[Back to KinaRank](../README.md)

Run all shell commands from the repository root.

## 2. Local installation

### Requirements

- Validated platform: Ubuntu 24.04 (Linux x86-64), Python 3.12.3. The installation checker requires Python 3.12 and the pinned dependency versions. Other platforms have not been validated.
- Activity mode: Python only.
- Phosphorylation mode: Python plus a working R 4.5.3 installation, a C/C++ and Fortran build toolchain, Git, `patch`, and development libraries required by the R packages (including curl, OpenSSL, XML, BLAS/LAPACK). Obtain R from [CRAN](https://cran.r-project.org/) or your system administrator. The R dependency installer does not install R itself or system packages.
- A legally obtained copy of the frozen reference files for the desired mode. These are separate from the software.

The examples below assume you have obtained the source repository and are running commands from its root directory, using Bash on Linux. Run local installations as an ordinary user, not as root.

### Reference data availability

**Reference files are not bundled in this repository.** Redistribution permissions and a public acquisition route for the exact integrated snapshots are not yet fully established. A complete local installation requires independently obtaining the corresponding licensed reference files with the relative paths and SHA-256 hashes in `environment/reference-data-release-manifest.json`. The local reference installer does not fetch restricted databases. As a verified exception, the separate OmniPath acquisition script below can reconstruct the exact canonical network content from the academic API, provided the upstream content has not changed. The four KLAIC references have a verified pinned upstream Git commit; see Option B for conditional acquisition after confirming applicable data permissions. Other reference files still require the authorized frozen snapshot. The CLI human kinome workbook retains only the original 528 ordered UniProt accessions and Gene Names; the web server retains its full annotation table. The CLI installer requires the exact validated two-column workbook, not a regenerated XLSX or the original full workbook.

See [DATA_SOURCES.md](DATA_SOURCES.md) for provenance, file layout and upstream sources, and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for licensing restrictions. Until an authorized acquisition route is available, use the web server if you do not have the exact local reference files.

Set `REFERENCE_DIR` to an existing, lawfully obtained reference directory outside the repository. It must contain the remaining required `1.data/` and, for phosphorylation mode, `engine/klaic/data/` trees. OmniPath can instead be obtained separately using `python scripts/fetch_omnipath.py` after Python dependencies are installed. Review the source-specific academic-use terms before retrieval. The script stops if canonical content has changed and never overwrites an existing network. An existing original byte-verified network can simply be retained; the reference installer accepts either the original or the validated canonical reconstruction. Do not use untrusted pickle files.

```bash
export REFERENCE_DIR=/absolute/path/to/licensed/reference-snapshot
```

### Option A: activity input only

Create an isolated Python environment, install the pinned dependencies, and install and check the activity references. `--examples` additionally requires the corresponding frozen example matrix; omit it if you intend to use only your own input.

```bash
python3.12 -m venv .venv-activity
source .venv-activity/bin/activate
python -m pip install -r environment/requirements-activity-linux.lock.txt
python -m pip check

# Optional: if OmniPath is absent from the authorized snapshot:
# python scripts/fetch_omnipath.py
python scripts/install_reference_data.py install \
    --source "$REFERENCE_DIR" --mode activity --examples
python scripts/check_install.py --mode activity --examples
```

Run the example (choose a new output directory for each run):

```bash
python kinarank.py --mode activity \
    --input 1.data/examples/example_activity_df.csv \
    --output results_activity --xlsx
```

### Option B: phosphorylation input

Use a separate Python environment for the full workflow:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements-linux.lock.txt
python -m pip check
```

Set the path to your R 4.5.3 interpreter and install the pinned R packages into a new empty library. The installer downloads and checks 76 source archives and reconstructs the validated DreamAI source from a fixed upstream commit plus the included patch. It installs 77 packages in the recorded order and tests DreamAI KNN and ComBat. An internet connection to upstream repositories is required unless a verified local cache and upstream source are provided.

```bash
export KINSIGHT_RSCRIPT=/absolute/path/to/R-4.5.3/bin/Rscript
export R_LIBS_USER="$PWD/.r-library"
export R_CACHE="$PWD/.r-cache"

python scripts/install_r_dependencies.py install \
    --rscript "$KINSIGHT_RSCRIPT" \
    --library "$R_LIBS_USER" --cache "$R_CACHE"
```

For analysis, use the same dedicated R library and isolate it from user/site configuration files:

```bash
export R_LIBS=""
export R_LIBS_SITE="$R_CACHE/empty-site-library"
export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null
export R_ENVIRON=/dev/null R_PROFILE=/dev/null
unset R_HOME
```

The four KLAIC data files were verified byte-for-byte against commit `d3dc977a2b31392f05973277e2c46662ac5449ce` of [KLAIC](https://github.com/ZhangMenghuan-Tongji/KLAIC). If they are missing from your reference snapshot, and only after confirming the applicable third-party data permissions, populate that snapshot using:

```bash
python scripts/fetch_klaic_data.py --target "$REFERENCE_DIR" --confirm-authorized
```

An existing authorized KLAIC Git clone can be used with `--git-repo /path/to/KLAIC`. The script reads the four pinned files, checks exact SHA-256 and file sizes against the release manifest, and refuses changed files or conflicting destinations. It does not deserialize pickle files. Availability in GitHub does not itself grant a right to use or redistribute third-party data; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). This optional acquisition route does not provide the other missing references.

Install the BRCA references and run the installation checker:

```bash
# Optional: if OmniPath is absent from the authorized snapshot:
# python scripts/fetch_omnipath.py
python scripts/install_reference_data.py install \
    --source "$REFERENCE_DIR" --mode phosphorylation --cancer BRCA --examples
python scripts/check_install.py --mode phosphorylation --cancer BRCA --examples \
    --rscript "$KINSIGHT_RSCRIPT" --library "$R_LIBS_USER" --cache "$R_CACHE"
```

Run the example:

```bash
python kinarank.py --mode phosphorylation \
    --input 1.data/examples/example_phos_df.csv \
    --cancer BRCA --output results_phosphorylation --xlsx
```

Other supported reference cohorts: CCRCC, COAD, GBM, HNSCC, LSCC, LUAD, OV, PDAC and UCEC. Choose the reference matching the uploaded cancer type. To install all ten cohorts and both example datasets, use `--mode all --examples` with the reference installer and installation checker (omit `--cancer`; retain the R options for the checker). The full frozen snapshot is approximately 445 MiB before compression. R source archives, R libraries and Python packages require additional disk space.
