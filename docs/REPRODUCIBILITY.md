# KinaRank reproducibility and limitations

[Back to KinaRank](../README.md)

> This document records validation before and after the repository directory reorganization.

## Pre-reorganization validation and limitations

- `environment/requirements-activity-linux.lock.txt` and `environment/requirements-linux.lock.txt` record tested Python package versions.
- `r-package-versions.tsv`, `r-install-order.tsv`, `r-source-release-manifest.tsv` and `dreamai-source-manifest.json` under `environment/` record the validated R environment and sources.
- `environment/reference-data-release-manifest.json` records the exact reference files used by the CLI release candidate. `environment/reference-data-manifest.json` records the audited original web-server snapshot; it is not the CLI installation manifest.
- `scripts/check_install.py` checks the requested environment and reference data before scientific analysis. A successful check is not a validation of every possible input.
- `scripts/compare_cli_results.py` supports maintainer comparisons against known reference results. The final CLI snapshot was evaluated on Ubuntu 24.04 using Python 3.12.3, R 4.5.3 and the validated reference files. All 20 reference and example files passed integrity checks. Both example workflows completed successfully (17 activity-input samples and 105 phosphorylation-input samples). All 20 scientific-output comparison checks (9 for activity mode and 11 for phosphorylation mode) passed against previously validated CLI outputs, including rankings, network metrics, regulatory paths, pairwise influence, and inferred kinase activities and source annotations where applicable.
- The R dependency installer was tested using an empty library and a verified offline source cache: all 76 archives and the reconstructed DreamAI source passed integrity checks; all 77 R packages passed version and library-path checks, and the DreamAI KNN and ComBat functional tests passed. This does not establish a complete public online installation route or validation on other platforms.
- Fixed versions and checksums improve reproducibility but do not guarantee bitwise identity across operating systems or numerical libraries. Candidate prioritization depends on the input activity, available evidence and network coverage.

Run `python kinarank.py --help` for command-line options. See the [data source documentation](DATA_SOURCES.md) for the frozen resource provenance and transformation details.

## Post-reorganization regression validation

The reorganized CLI implementation was evaluated on
December 6, 2026, using Linux, Python 3.12.3, R 4.5.3,
and the previously validated frozen reference snapshot.

| Validation item | Result |
| --- | --- |
| Python pinned dependencies | 87/87 passed |
| R package versions and library paths | 77/77 passed |
| Reference and example files | 20/20 passed |
| Internal Python module imports | 10/10 passed |
| DreamAI KNN and ComBat functional tests | Passed |
| Activity example | 17 samples, 170 candidate records |
| Phosphorylation example | 105 samples, 707 candidate records |
| Activity scientific and export checks | 9/9 passed |
| Phosphorylation scientific and export checks | 11/11 passed |
| Input and core resource/engine SHA-256 checks | Passed in both modes |
| Preprocessing timeout and recovery tests | 9/9 passed |

Both example workflows completed successfully, including
Excel export and phosphorylation preprocessing QC outputs.

The phosphorylation workflow produced an integrated kinase
activity matrix containing 183 kinases across 105 input
samples. Both the inferred activity matrix and the activity
source annotation matrix passed comparison against the
previously validated CLI baseline.

Scientific numerical comparisons used a relative tolerance
of 1e-10 and an absolute tolerance of 1e-12. Structured
scientific results were compared against the previous CLI
baseline, while exported tables were checked for consistency
with the corresponding scientific result object.

These tests support scientific-output equivalence for the
tested workflows following repository reorganization.
They do not establish bitwise identity of all output files,
validation of every possible input, or a complete public
acquisition route for third-party reference datasets.
