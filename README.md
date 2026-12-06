# KinaRank: Beyond Kinase Activity

**Network-informed kinase target prioritization**

[Web server](https://compbiozhanglab.com/kinarank/) · [Online tutorial](https://compbiozhanglab.com/kinarank/tutorial) · [Data sources](docs/DATA_SOURCES.md) · [Third-party notices](docs/THIRD_PARTY_NOTICES.md)

## Availability

KinaRank is freely accessible without registration through the [web server](https://compbiozhanglab.com/kinarank/), where users can run both analysis modes, explore example results, and consult the [online tutorial](https://compbiozhanglab.com/kinarank/tutorial).

This repository provides the source code for the command-line implementation of the scientific workflow. Third-party reference datasets are not bundled, and a complete public acquisition route for the frozen reference snapshot is not yet available. Local execution requires the appropriate reference files obtained under their applicable terms. Users without these files can use the hosted web server. See [Data sources](docs/DATA_SOURCES.md) and [Third-party notices](docs/THIRD_PARTY_NOTICES.md).

## Overview

KinaRank prioritizes candidate kinases for individual samples by integrating kinase activity with directional signaling influence and network non-bypassability. It is designed to complement, rather than replace, kinase activity inference. Candidate rankings and drug–target annotations support hypothesis generation and experimental follow-up; they do not establish causal dependency, treatment efficacy or clinical recommendations.

The web server accepts two types of input. This repository contains the command-line implementation of the scientific workflow, not a deployment package for the hosted web service.

| Input mode | Workflow |
| --- | --- |
| Activity | User-provided human kinase activities → sample-specific network analysis → kinase prioritization. |
| Phosphorylation | Quantitative phosphosite matrix → cancer-matched reference preprocessing → activity inference → sample-specific network analysis → kinase prioritization. |

In phosphorylation mode, the preprocessing uses DreamAI KNN imputation (k = 10) and ComBat batch adjustment. Activity-indicating phosphosites are used preferentially when available, with KLAIC substrate-based inference (KL90, STRING700, minimum five substrates) as the complementary approach. The ranking combines activity, directional influence and non-bypassability (weights 0.3, 0.6 and 0.1, respectively).

## 1. Web server

KinaRank is available without registration at **https://compbiozhanglab.com/kinarank/**. Online examples and a tutorial are provided. Avoid uploading identifiable or sensitive patient data. Download results before the retention period expires; see the web server's Privacy Policy for details.

### Example datasets

| Input mode | Example input | Original source |
| --- | --- | --- |
| Activity | `example_activity_df.csv`: 143 kinases × 17 sarcoma cell lines | Lee et al. (2024), Dataset EV6, worksheet `Activity landscapes` ([DOI](https://doi.org/10.1038/s44320-023-00004-7)). |
| Phosphorylation | `example_phos_df.csv`: 41,372 phosphosite rows × 105 BRCA samples | CPTAC BRCA phosphoproteomics obtained through LinkedOmicsKB ([download page](https://kb.linkedomics.org/download)). |

The activity example uses the original published scores for a subset of kinases, with gene names mapped to UniProt accessions. KinaRank uses these scores directly without recalculating or additionally normalizing them. In phosphorylation mode, KinaRank instead infers activity from the uploaded phosphosite matrix after reference-assisted preprocessing. See [DATA_SOURCES.md](docs/DATA_SOURCES.md) for provenance and [THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md) for applicable terms. The exact acquisition and redistribution terms for the BRCA example remain under review.

## 2. Local installation

### Requirements

- Validated platform: Ubuntu 24.04 (Linux x86-64), Python 3.12.3. The installation checker requires Python 3.12 and the pinned dependency versions. Other platforms have not been validated.
- Activity mode: Python only.
- Phosphorylation mode: Python plus a working R 4.5.3 installation, a C/C++ and Fortran build toolchain, Git, `patch`, and development libraries required by the R packages (including curl, OpenSSL, XML, BLAS/LAPACK). Obtain R from [CRAN](https://cran.r-project.org/) or your system administrator. The R dependency installer does not install R itself or system packages.
- A legally obtained copy of the frozen reference files for the desired mode. These are separate from the software.

The examples below assume you have obtained the source repository and are running commands from its root directory, using Bash on Linux. Run local installations as an ordinary user, not as root.

### Reference data availability

**Reference files are not bundled in this repository.** Redistribution permissions and a public acquisition route for the exact integrated snapshots are not yet fully established. A complete local installation requires independently obtaining the corresponding licensed reference files with the relative paths and SHA-256 hashes in `environment/reference-data-release-manifest.json`. The local reference installer does not fetch restricted databases. As a verified exception, the separate OmniPath acquisition script below can reconstruct the exact canonical network content from the academic API, provided the upstream content has not changed. The four KLAIC references have a verified pinned upstream Git commit; see Option B for conditional acquisition after confirming applicable data permissions. Other reference files still require the authorized frozen snapshot. The CLI human kinome workbook retains only the original 528 ordered UniProt accessions and Gene Names; the web server retains its full annotation table. The CLI installer requires the exact validated two-column workbook, not a regenerated XLSX or the original full workbook.

See [DATA_SOURCES.md](docs/DATA_SOURCES.md) for provenance, file layout and upstream sources, and [THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md) for licensing restrictions. Until an authorized acquisition route is available, use the web server if you do not have the exact local reference files.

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

An existing authorized KLAIC Git clone can be used with `--git-repo /path/to/KLAIC`. The script reads the four pinned files, checks exact SHA-256 and file sizes against the release manifest, and refuses changed files or conflicting destinations. It does not deserialize pickle files. Availability in GitHub does not itself grant a right to use or redistribute third-party data; see [THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md). This optional acquisition route does not provide the other missing references.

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

## 3. Input format

Use UTF-8 CSV or TSV files, with one identifier column followed by one or more uniquely named sample columns. Values must be numeric or missing (empty, NA); infinite values and duplicate identifiers are not supported. Use compatible quantitative scales across samples.

- Activity: human UniProt kinase accessions in the first column, activity scores in the remaining columns. Positive scores are used for candidate selection in this mode. Unknown accessions are excluded.
- Phosphorylation: UniProt phosphosite identifiers such as `P12345_S123` in the first column, processed quantitative phosphosite values in the remaining columns (not raw mass spectrometry files). Choose the cancer reference that matches the input. Adequate reference overlap and quantification coverage are required. Single-sample inputs are supported; ComBat uses mean-only adjustment for a singleton batch, making biological effects and batch effects difficult to distinguish. Prefer multiple comparable samples whenever possible.

Consult the [online tutorial](https://compbiozhanglab.com/kinarank/tutorial) for input details.

## 4. Output files

All analyses write to a new directory specified with `--output`. Use `--xlsx` to add optional Excel exports.

| File | Content |
| --- | --- |
| `kinase_ranking.csv` | Sample-specific prioritized kinase candidates |
| `sample_summary.csv` | Sample status and candidate counts |
| `network_metrics.csv` | Network-derived metrics |
| `regulatory_paths.tsv` | Supporting regulatory paths |
| `target_prioritization.csv` | Detailed candidate prioritization |
| `pairwise_influence.json` | Pairwise influence information |
| `result.json` | Structured analysis results |
| `run_metadata.json` | Input hash, resource hashes, parameters, run status and provenance |
| `kinase_ranking.xlsx` | Optional ranking workbook |

Phosphorylation mode additionally exports `kinase_activity.csv`, `kinase_activity_source.csv`, optional `kinase_activity.xlsx`, `preprocessing.log`, and `preprocessing_qc.pdf`, `.png` and `.svg`. The activity and source matrices contain the uploaded samples, rather than the full combined reference cohort. Activity-input mode does not re-export the user-supplied activity matrix.

## 5. Reproducibility and limitations

- `environment/requirements-activity-linux.lock.txt` and `environment/requirements-linux.lock.txt` record tested Python package versions.
- `r-package-versions.tsv`, `r-install-order.tsv`, `r-source-release-manifest.tsv` and `dreamai-source-manifest.json` under `environment/` record the validated R environment and sources.
- `environment/reference-data-release-manifest.json` records the exact reference files used by the CLI release candidate. `environment/reference-data-manifest.json` records the audited original web-server snapshot; it is not the CLI installation manifest.
- `scripts/check_install.py` checks the requested environment and reference data before scientific analysis. A successful check is not a validation of every possible input.
- `scripts/compare_cli_results.py` supports maintainer comparisons against known reference results. The final CLI snapshot was evaluated on Ubuntu 24.04 using Python 3.12.3, R 4.5.3 and the validated reference files. All 20 reference and example files passed integrity checks. Both example workflows completed successfully (17 activity-input samples and 105 phosphorylation-input samples). All 20 scientific-output comparison checks (9 for activity mode and 11 for phosphorylation mode) passed against previously validated CLI outputs, including rankings, network metrics, regulatory paths, pairwise influence, and inferred kinase activities and source annotations where applicable.
- The R dependency installer was tested using an empty library and a verified offline source cache: all 76 archives and the reconstructed DreamAI source passed integrity checks; all 77 R packages passed version and library-path checks, and the DreamAI KNN and ComBat functional tests passed. This does not establish a complete public online installation route or validation on other platforms.
- Fixed versions and checksums improve reproducibility but do not guarantee bitwise identity across operating systems or numerical libraries. Candidate prioritization depends on the input activity, available evidence and network coverage.

Run `python kinarank.py --help` for command-line options. See the [data source documentation](docs/DATA_SOURCES.md) for the frozen resource provenance and transformation details.

## 6. License and citation

The MIT license in this repository applies to original KinaRank software for which the copyright holders have licensing authority. Third-party software, including KLAIC and DreamAI patches, retains its own terms and attribution. Reference and example data are excluded from the MIT grant. See [LICENSE](LICENSE), [THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md) and [patches/README.md](patches/README.md).

A software citation record is provided in [CITATION.cff](CITATION.cff). The listed software authors are Menghuan Zhang, Yizhi Zhang and Yong Zhang. A formal software release version and manuscript DOI are not yet specified. Cite the applicable upstream methods and databases as well.

## 7. Contact

Prof. Yong Zhang  
School of Life Sciences and Technology, Tongji University, Shanghai, China  
Email: yzhang@tongji.edu.cn

For technical questions, include the input mode, software version, relevant error message and a minimal non-sensitive example where possible. Do not post private inputs, job IDs or patient data in public issues.
