# KinaRank usage guide

[Back to KinaRank](../README.md)

## Availability

KinaRank is freely accessible without registration through the [web server](https://compbiozhanglab.com/kinarank/), where users can run both analysis modes, explore example results, and consult the [online tutorial](https://compbiozhanglab.com/kinarank/tutorial).

This repository provides the source code for the command-line implementation of the scientific workflow. Third-party reference datasets are not bundled, and a complete public acquisition route for the frozen reference snapshot is not yet available. Local execution requires the appropriate reference files obtained under their applicable terms. Users without these files can use the hosted web server. See [Data sources](DATA_SOURCES.md) and [Third-party notices](THIRD_PARTY_NOTICES.md).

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

The activity example uses the original published scores for a subset of kinases, with gene names mapped to UniProt accessions. KinaRank uses these scores directly without recalculating or additionally normalizing them. In phosphorylation mode, KinaRank instead infers activity from the uploaded phosphosite matrix after reference-assisted preprocessing. See [DATA_SOURCES.md](DATA_SOURCES.md) for provenance and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for applicable terms. The exact acquisition and redistribution terms for the BRCA example remain under review.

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
