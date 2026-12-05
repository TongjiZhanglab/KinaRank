# KinaRank reference data

Reference snapshot audited on 2026-12-04; provenance and example-source verification updated on 2026-12-05. This document describes the reference inputs used by the validated KinaRank command-line and web-server workflows. The reference files are not all covered by the software license. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for source-specific terms and release status. This is a provenance record, not a grant of redistribution rights.

## 1. Required reference resources

Paths are relative to the KinaRank installation directory. Activity-input mode uses the human kinome, signed regulatory network and drug annotations. Phosphorylation-input mode additionally uses activity-indicating sites, KLAIC resources and the selected cancer-type reference matrix.

| Resource | Path | Source and snapshot information |
| --- | --- | --- |
| Human kinome | `1.data/human_kinome/final_human_protein_kinase_with_anno.xlsx` | Internal KinaseNetwork human kinase list (528 kinases). The CLI release candidate retains only UniprotID and Gene Names in the original row order. The full web-server annotation table remains unchanged. Exact underlying classification release not confirmed. |
| Regulatory network | `1.data/OmniPath/omnipath_interactions.parquet` | OmniPath interaction table, 86,189 records before downstream filtering. Local notebook records `omnipath.interactions.OmniPath.get()`; local snapshot file dated August 2026. Exact upstream release and request metadata not retained in the inspected code. |
| Drug annotations | `1.data/drug_targets/fda_pki_kinase_target_merged.csv` | ChEMBL mechanism-of-action records, curated FDA mechanism-of-action annotations and KinoBeads binding evidence; see Section 4 for the validated trimmed release candidate. |
| Activity-indicating phosphosites | `1.data/human_kinome/activity_indicating_sites.csv` | 1,410 sites across 312 human kinases, derived from PhosphoSitePlus, internal CSPred study resources and the KLAIC curated library. |
| Curated KSRs | `engine/klaic/data/curated_lib.csv` | KLAIC curated kinase–substrate relationships; 20,719 distinct pairs, 414 kinases and 14,628 substrate sites. |
| Context associations | `engine/klaic/data/string700.pkl` | STRING v12.0 associations (combined score >= 700), supplemented by kinase–protein associations from Buljan et al. (2020). |
| Protein sequences | `engine/klaic/data/uniprot_human_protein_fasta.pkl` | KLAIC human UniProt sequences; an upstream FASTA filename indicates 2026-06-15. Exact UniProt release remains unconfirmed. |
| Kinase ID mapping | `engine/klaic/data/kl_kinase_gname2uid.pkl` | KLAIC mapping from Kinase Library kinase names to UniProt accessions; an upstream mapping filename indicates 2025-11-28. Exact database release remains unconfirmed. |
| Reference phosphoproteomes | `1.data/bg_cohort_phos_linkedomicskb/<cancer>/<cancer>.csv` | LinkedOmicsKB CPTAC pan-cancer phosphoproteomes; ten cancer types, using frozen UniProt-mapped matrices. |

### Human kinome and regulatory network

The human kinase annotations integrate the KinaseNetwork list with kinase group/family and receptor annotations. The local construction notebook records the annotation logic, although the exact release of the upstream kinase classification resource is not established. Gene display names use the first name in the Gene Names field. On 2026-12-05, the two-column release candidate was extracted without reordering or changing any values. The workbook round-trip, the complete ordered accession-to-gene mapping returned by `load_gene_map()` and the ordered kinase series returned by `load_kinome()` all matched the original. A CLI source scan found no other dependence on the removed annotation fields. This targeted loader-equivalence test was followed by an end-to-end evaluation of the final CLI reference snapshot: all 20 reference and example files passed integrity checks, and both example workflows reproduced the previously validated scientific outputs in all 20 comparison checks. Public acquisition and installation of the complete reference snapshot remain separate outstanding tasks.

- Original web-server workbook: 528 rows, 19 columns, 265,505 bytes; SHA-256 `537536c5c712fe80956f119855cd4e0346bcc56ea080e4531afbc0ecf4b12413`.
- Minimal CLI workbook: 528 rows, 2 columns, 17,102 bytes; SHA-256 `2fcd3ce844b5e18efb2f2a92ec6802f1f7f4a5040a509cf57ead77b0165288d1`.
- Minimal canonical content SHA-256 (ordered CSV, UTF-8, LF, header, no index): `7e0cc8f68f825ebba19e9401d799b949bbe645504ef8afceea3caf0ccdcaea2d`.

The release installer uses the exact XLSX fingerprint; the canonical hash is additional provenance. The filename is unchanged for compatibility. Removing unused annotations reduces the third-party data footprint but does not establish redistribution permission for the underlying kinase list or UniProt mapping. Retain attribution and confirm source-specific rights before publication.

The OmniPath snapshot includes source and reference metadata. KinaRank constructs its signed regulatory network from consensus direction and stimulation/inhibition information. The original local snapshot is retained for reproducibility rather than silently replaced by a current API download.

On 2026-12-05, the academic API query `https://omnipathdb.org/interactions?datasets=omnipath&organisms=9606&fields=sources,references,curation_effort&license=academic` returned all 86,189 original records. All 15 fields matched after sorting rows and evidence tokens and deriving the four client fields. Raw API SHA-256 observed: `0571acb6c44a3b0fec8d134f1f875b85ae0f1e4cad57534617376cb4b715b381`. The canonical UTF-8 CSV serialization (fixed column order, sorted rows and evidence tokens, LF, no index) has SHA-256 `9de445bafadbe9b259be327954309dee3a00933fb71f8c744a97c7e86b113208`. The reconstructed Parquet observed on the validated Linux environment had SHA-256 `b278109a9c1216d0c4ce4a9d7812e5eff922e4b5735f7a115630985bab067ad4`.

The 17-sample activity example produced identical ranking tables within relative and absolute tolerances of 1e-12. Complete reports differed only at 33 floating-point values within that tolerance. This validates the tested example, not all possible inputs. `scripts/fetch_omnipath.py` checks the canonical hash and refuses changed content; `scripts/install_reference_data.py` accepts the original byte-identical file or the verified canonical reconstruction. The API is not an immutable archive: future availability of identical content is not guaranteed. Academic retrieval does not by itself authorize redistribution or all public-server uses; retain source-specific license obligations.

Source links: [UniProt](https://www.uniprot.org/), [OmniPath](https://omnipathdb.org/), [OmniPath resource metadata](https://omnipathdb.org/info).

## 2. Activity-indicating phosphorylation sites

The reference includes three non-disjoint biological/evidence components:

1. **Curated activating sites (819):** PhosphoSitePlus `Regulatory_sites` (header `011725`, interpreted as January 17, 2025), known critical sites from the internal CSPred Supplementary Table 3, and reported or specifically selected sites from internal Supplementary Table 5. PhosphoSitePlus records were restricted to kinase-associated S/T/Y phosphorylation with the function annotation `enzymatic activity, induced`. The intermediate curated activation table was restricted to the KinaRank human kinome.
2. **Additional CSPred sites (60):** internal Supplementary Table 3 was filtered to exclude `Others`, sites already present in the curated activation set and proteins outside the human kinome. All 60 retained sites have the label `New critical phos-site`. This internal table contains 106 entries with that label; its relationship to the final published supplementary tables has not been established. It must not be replaced silently by a published table of a different version.
3. **Autophosphorylation sites (749):** extracted from the KLAIC curated KSR library after restricting kinase accessions to the human kinome. Retained sites have the same kinase and substrate protein accession and exactly one distinct annotated upstream kinase in the filtered library. This is annotation-based specificity, not proof of exclusive biological regulation.

The first two components contain 879 distinct activation-associated sites; 218 sites overlap with the autophosphorylation set. Merging by site and retaining the union of source/evidence labels gives 1,410 distinct sites. Curated evidence has weight 1; CSPred evidence uses its percentile rank. For overlapping records the maximum weight is retained.

| Source category | Sites |
| --- | ---: |
| Activation only | 661 |
| Autophosphorylation only | 531 |
| Both | 218 |

| Evidence category | Sites |
| --- | ---: |
| Curated only | 1,350 |
| CSPred only | 56 |
| Both | 4 |

The observed weights range from 0.950074 to 1. The reference table was reconstructed from the frozen intermediate activation table, internal CSPred Table 3, human kinome and KLAIC curated KSRs on 2026-12-04. All 1,410 rows and eight columns matched the existing research reference after sorting, with numerical tolerance of 1e-12. The research reference and production reference also matched at the byte level. This validates the reconstruction from these intermediate inputs, not reconstruction of every upstream database from scratch.

Source links: [CSPred repository](https://github.com/ZhangMenghuan-Tongji/CSPred), [PhosphoSitePlus](https://www.phosphosite.org/), [KLAIC repository](https://github.com/ZhangMenghuan-Tongji/KLAIC).

## 3. KLAIC reference resources

KinaRank incorporates KLAIC for substrate-based inference when applicable. The validated configuration is KL90, string700 context filtering, and at least five quantified substrates. It differs from the default KLAIC example configuration.

The KLAIC README describes curated annotations from PhosphoSitePlus, PTMsigDB excluding iKiP-DB entries, and the GPS 5.0 gold-standard set. A local upstream PTMsigDB filename indicates v2.0.0. STRING700 also includes Buljan et al. kinase–protein associations ([DOI](https://doi.org/10.1016/j.molcel.2020.07.001)). Curated relationships are not excluded by the context filter applied to Kinase Library-derived candidates.

The KLAIC software provenance is recorded separately in `engine/klaic/PROVENANCE.md`. The four frozen data files were independently verified on 2026-12-05 against Git blobs at KLAIC commit `d3dc977a2b31392f05973277e2c46662ac5449ce`, under `KLAIC/src/klaic/data/`. All four match the private CLI release byte-for-byte. The production curated CSV differs only by an extra terminal newline; the other three match production exactly. The pinned acquisition script `scripts/fetch_klaic_data.py` checks both exact SHA-256 and size before installing into an authorized reference snapshot. This documents technical provenance, not clearance to redistribute upstream data. The installed Kinase Library Python package used in validation is `kinase-library==1.8.0`.

## 4. Drug–kinase annotations

The original production CSV contains 2,207 records: ChEMBL (374), curated FDA_MOA (398), KinoBeads (165), and KiRHub (1,270). ChEMBL mechanism/target/molecule API queries and local drug-name and accession mapping were recorded in the construction notebook; the exact ChEMBL release has not been established. The local FDA inhibitor input filename indicates 2026-10-08. The maintainers confirmed on 2026-12-05 that FDA_MOA was independently curated from FDA-approved drug labeling, and that KinoBeads was derived from Supplementary Table 2 of Reinecke et al. (2024). KinoBeads records were harmonized to drug names and filtered using an apparent Kd threshold of <= 100 in the source table's units; confirm the units against the retained workbook before publication.

The runtime prioritizes ChEMBL, FDA_MOA, then KinoBeads in drug–accession deduplication and excludes KiRHub. The proposed CLI data file therefore removes only KiRHub rows, retaining 937 input records. On 2026-12-04, the production annotation loader returned identical dictionaries for both files (140 kinases; 538 annotations). Although key insertion order differed, final catalogs for all 94 drugs were identical in four tested activity scenarios: all missing, all zero, equal high, and mixed activity. These are targeted equivalence tests, not a proof for every possible input. The original production file remains unchanged.

- Original production SHA-256: `9237e6ad81f6e041579789a7da43c86df104b1bb26a8d5edaa13e61a3854ff5a`
- Trimmed release-candidate SHA-256: `68f9978e82d2fe9ba0dbc99c495cc3c72845a47cf2abd0fe4eba811c02d630a9`

Source-specific provenance and attribution:

- **ChEMBL (374 records):** [ChEMBL](https://www.ebi.ac.uk/chembl/), mechanism-of-action records, [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). Compound and target identifiers were harmonized and records selected for the approved kinase-inhibitor list. The exact ChEMBL release remains unconfirmed.
- **FDA_MOA (398 records):** Independently curated drug–kinase mechanism-of-action facts from FDA-approved prescribing information, available through [Drugs@FDA](https://www.accessdata.fda.gov/scripts/cder/daf/). Preserve the original label references where available. This is a local compilation, not an FDA-endorsed database or a claim that manufacturer-authored labeling is wholly public domain.
- **KinoBeads (165 records):** Reinecke M, Brear P, Vornholz L, et al. Chemical proteomics reveals the target landscape of 1,000 kinase inhibitors. *Nature Chemical Biology* 20, 577–585 (2024). [DOI: 10.1038/s41589-023-01459-3](https://doi.org/10.1038/s41589-023-01459-3). Supplementary Table 2 (drug matrix of target affinity values; publisher filename `41589_2023_1459_MOESM3_ESM.xlsx`). The article uses [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), subject to separately indicated exclusions. KinaRank selects relevant drugs and affinities and maps compound names and kinase identifiers. Retain attribution and modification notices; inspect the exact retained workbook for separate terms and record its checksum. The associated raw proteomics archive is not the direct source of these 165 records.

These provenance confirmations resolve the source-identification question. The proposed merged data license is CC BY-SA 4.0 for rights the maintainers can license, with source-specific notices retained, subject to final rights review and maintainer approval. It does not relicense the original sources or extend the software MIT license to the data.

## 5. Cancer-type reference phosphoproteomes

The maintainers confirmed that the source was the [LinkedOmicsKB official download page](https://kb.linkedomics.org/download), which identifies Release 1 (May 8, 2023). Exact byte-level matching of the historical downloaded input files to that release has not been independently established. Cite Liao Y et al., A proteogenomics data-driven knowledge base of human cancer, *Cell Systems* (2023), [PMID 37619559](https://pubmed.ncbi.nlm.nih.gov/37619559/). The inspected construction notebook reads per-cancer UniProt-mapped phosphoproteomic matrices, removes all-missing rows and exports the reference CSVs. The frozen references are not the separately generated imputed matrices from the research workflow.

Supported cancer types: BRCA, CCRCC, COAD, GBM, HNSCC, LSCC, LUAD, OV, PDAC and UCEC. All ten reference CSVs were verified byte-for-byte between the research and production servers. The reference snapshot contains 1,030 sample columns across the ten cohorts:

| Cohort | Sample columns |
| --- | ---: |
| BRCA | 122 |
| CCRCC | 103 |
| COAD | 97 |
| GBM | 99 |
| HNSCC | 108 |
| LSCC | 108 |
| LUAD | 110 |
| OV | 83 |
| PDAC | 105 |
| UCEC | 95 |
| **Total** | **1,030** |

A fixed data archive (for example, a versioned Zenodo record) is the proposed distribution route, contingent on confirmation of the applicable source permissions. No public archive URL or DOI has yet been established.

At runtime KinaRank uses the selected background cohort for joint preprocessing, including coverage filtering, DreamAI KNN imputation and ComBat adjustment. In a single-sample uploaded batch ComBat switches to mean-only adjustment; biological variation and batch effects may be difficult to distinguish. Multi-sample uploads are preferable when available.

## 5.1. Example inputs

### Activity mode

`1.data/examples/example_activity_df.csv` contains published activity scores for 143 kinases across 17 sarcoma cell lines from Lee CY et al., *Illuminating phenotypic drug responses of sarcoma cells to kinase inhibitors by phosphoproteomics*, Molecular Systems Biology (2024), [DOI 10.1038/s44320-023-00004-7](https://doi.org/10.1038/s44320-023-00004-7), [PMID 38177929](https://pubmed.ncbi.nlm.nih.gov/38177929/).

The direct source is Dataset EV6 (`44320_2023_4_MOESM7_ESM.xlsx`), worksheet `Activity landscapes`, which contains scores for 383 kinases and 17 cell lines. The `Kinase list` worksheet provides gene-to-UniProt mappings. On 2026-12-05, the supplied source workbook and frozen example CSV were independently compared: all 143 accessions mapped unambiguously to source rows, all 17 sample column names and their order matched, and all 2,431 values matched within absolute tolerance 1e-12. No activity scores were recalculated or additionally normalized. The historical rule used to select the 143 kinases from the source matrix has not been established; do not infer that the subset is the `Druggable activity landscapes` worksheet or claim a particular selection criterion.

- Audited original workbook SHA-256: `62b6edfa6c5162f599a0e8496a9a5d71cfd61b965d8f352a98c92f6a44af910a`.
- Audited example CSV SHA-256: `8ceed4b3534c9d4b823522d42d841e2ae294433856f6af2fcd91c257cc6410fd` (44,365 bytes).

The [article's rights statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10883282/) applies CC0 1.0 to associated research data unless separately indicated. No separate restriction was apparent in the workbook's `Info` sheet. Retain scholarly attribution and verify any separately applicable terms before release. The source workbook itself is not required by the runtime. This example demonstrates downstream prioritization from externally computed activities, rather than benchmarking KinaRank's own activity inference.

### Phosphorylation mode

`1.data/examples/example_phos_df.csv` is the existing BRCA example with 41,372 phosphosite rows and 105 sample columns, attributed to CPTAC phosphoproteomics obtained through LinkedOmicsKB. It illustrates preprocessing and activity inference followed by network-based prioritization. It is distinct as an input artifact from the 122-sample BRCA reference matrix; this distinction does not establish sample independence or disjointness. Exact upstream row/value provenance and sample overlap have not been independently checked in this documentation update. Its bytes remain unchanged. Review its redistribution terms together with those of the background cohorts.

## 6. Integrity and reproducibility

`environment/reference-data-manifest.json` records the original production snapshot, including exact file sizes and SHA-256 values. It must be retained unchanged as an audit record. The release-specific manifest must separately identify the trimmed drug candidate, the chosen canonical KLAIC CSV and the minimal human kinome workbook; it must not claim that changed files have their original hashes. The earlier CLI manifest passed local installation and verification of all 20 files on 2026-12-05. The updated manifest incorporates the validated minimal kinome; the new private snapshot passed all 20 file checks on 2026-12-05. Public acquisition and redistribution permissions remain to be established.

On 2026-12-04, 17 of 18 core reference files matched byte-for-byte across research and production servers. The remaining file, `curated_lib.csv`, matched exactly after normalizing terminal LF characters to a single newline. All 20,719 KSR records were unchanged.

- Production curated CSV SHA-256: `ed458eda9d1d855b673203005d784230cff537f8cf83f58d3b26abf6e50f66d2`
- Canonical/research CSV SHA-256: `153d15ff6e9eb506cde50b3034b3909ee4cd01746bc4b246dbaa8ca5113cccb7`

The example workflows were tested in clean Python and R dependency environments on Linux, using the frozen reference inputs and the existing R interpreter. This does not constitute cross-platform or independent upstream data-retrieval validation.

## 7. Reference data availability

Reference data distribution is subject to the respective source terms. Until source-specific permissions, acquisition locations and the release manifest are finalized, no public download of the complete frozen snapshot is promised. Users should not substitute unversioned current database downloads and assume exact reproducibility. The software license does not supersede third-party data terms.
