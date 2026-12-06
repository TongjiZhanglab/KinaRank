# Third-party notices and reference data terms

Review date: 2026-12-05. This is a preliminary attribution and release-readiness record. It does not grant permissions on behalf of any third party or certify that the integrated data can be redistributed. Outstanding items must be resolved before distributing affected files or offering new public data access.

## 1. Scope of the KinaRank software license

The proposed MIT license covers only original KinaRank software for which the project has authority to grant that license. Third-party code retains its applicable license, copyright notices and attribution requirements. Reference data, database extracts, derived tables, example datasets and trained/reference resources are not automatically MIT-licensed. The same distinctions apply to GitHub releases and external data archives.

## 2. Third-party software

| Component | Validated version or provenance | Notice / next action |
| --- | --- | --- |
| KLAIC | See `engine/klaic/PROVENANCE.md` | Preserve the upstream MIT license and original copyright notice; confirm authorization for any correction of copyright attribution. Cite the KLAIC study and repository. Data terms are separate. |
| Kinase Library Python package | 1.8.0 | Install as an external dependency; review the license shipped with this exact package and terms for its bundled scoring matrices. Do not infer the package license from the web application. |
| DreamAI | 0.1.0, locally adapted R source | Local package DESCRIPTION declares GPL (>= 2); some included files have separate GPL notices. Confirm exact upstream commit, local patch, applicable per-file terms, and obligations before distributing source. Preserve notices and corresponding source where required. |
| R / Bioconductor packages | R 4.5.3; Bioconductor 3.22; sva 3.58.0; impute 1.84.0 | Obtain from upstream repositories under their own licenses. See the R environment manifests for tested versions and dependencies. |
| Python dependencies | See `environment/requirements-activity-linux.lock.txt` and `environment/requirements-linux.lock.txt` | Installed separately under their respective licenses. Do not relicense or bundle site-packages. |

Upstream repositories: [KLAIC](https://github.com/ZhangMenghuan-Tongji/KLAIC), [Kinase Library](https://kinase-library.mit.edu/), [DreamAI](https://github.com/WangLab-MSSM/DreamAI), [Bioconductor](https://bioconductor.org/), [CRAN](https://cran.r-project.org/).

## 3. Data attribution and redistribution status

| Source | Confirmed terms or evidence | Release decision |
| --- | --- | --- |
| UniProt | CC BY 4.0 for copyrightable database content; [license](https://www.uniprot.org/help/license). | UniProt-only extracts may be prepared with proper attribution, source/date and modification notices. Mixed-source kinase tables require additional review. |
| STRING | CC BY 4.0 for STRING data; [licensing](https://string-db.org/cgi/access?footer_active_subpage=licensing). | The KinaRank context file is a mixed STRING/Buljan resource; do not approve the whole file based only on STRING's license. |
| PhosphoSitePlus (PSP) | The actual `Regulatory_sites` file header (`011725`) identifies CC BY-NC-SA 3.0 Unported and specific attribution requirements. Current [website terms](https://www.phosphosite.org/psp/legal/terms-and-conditions) describe separate access and data permissions. | Review the agreement applicable to the acquired snapshot, compatibility of integrated data, and web-service use. No new public distribution of affected files pending review. |
| PTMsigDB | Local source filename indicates v2.0.0; iKiP-DB entries excluded. | Confirm terms for the exact file and upstream annotations; exclusion of iKiP-DB alone does not establish redistribution rights. |
| GPS 5.0 | Gold-standard set described in KLAIC README. | Confirm the exact dataset and its terms. |
| Buljan et al. | [2020 study](https://doi.org/10.1016/j.molcel.2020.07.001); article is CC BY-NC-ND 4.0. | Verify terms applying to the actual supplementary/data file; article license alone is not clearance for the transformed context network. |
| CSPred | [Project repository](https://github.com/ZhangMenghuan-Tongji/CSPred); the local internal tables have not been matched to the published versions. | Confirm project authority, file provenance and upstream data terms before making tables publicly available. |
| Kinase classification / KinHub | Internal KinaseNetwork compilation. | The CLI workbook now retains only 528 ordered UniProt accession/Gene Names pairs from the original table; group/family and other unused annotations are excluded. Confirm the underlying list provenance and terms before distributing even this minimal extract. |
| OmniPath | [Official site](https://omnipathdb.org/) and [resource metadata](https://omnipathdb.org/info) state that source-specific licenses carry through to the integrated data. | Review the exact snapshot's source list and rights. Academic-use API access alone is not evidence of unrestricted redistribution. On 2026-12-05 the academic API reproduced the 86,189-record network, and the canonical reconstruction was validated against the 17-sample activity example. Obtain it directly using `scripts/fetch_omnipath.py` if permitted by the applicable terms; this is not a frozen upstream URL or a grant of redistribution/public-service rights. Do not replace the network with a changed snapshot. |
| ChEMBL | CC BY-SA 3.0 Unported; [official site](https://www.ebi.ac.uk/chembl/). | Retain attribution and comply with share-alike where applicable. Verify compatibility for the merged drug table. |
| FDA_MOA | Maintainer-confirmed independent curation of drug–kinase facts from FDA-approved labeling (398 records); [Drugs@FDA](https://www.accessdata.fda.gov/scripts/cder/daf/), [FDA terms](https://open.fda.gov/terms/). | Factual annotations have a clear reuse basis; review for copied protected expression or third-party content and preserve label provenance. Do not claim all labeling is public domain. |
| KinoBeads | Reinecke et al., *Nat Chem Biol* 20, 577–585 (2024), [DOI](https://doi.org/10.1038/s41589-023-01459-3), Supplementary Table 2 (`41589_2023_1459_MOESM3_ESM.xlsx`); article [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) with exceptions for separately identified material. 165 processed records. | Retain author attribution, DOI, license link and modification notices; verify separate workbook terms and exact source checksum before redistribution. |
| LinkedOmicsKB | Maintainer-confirmed [official download page](https://kb.linkedomics.org/download), identifying Release 1 (May 8, 2023); Liao et al., *Cell Systems* (2023), [PMID 37619559](https://pubmed.ncbi.nlm.nih.gov/37619559/). | Retain attribution to LinkedOmicsKB, CPTAC and original cohort studies. Exact historical download identity and permission for redistributed processed matrices remain to be confirmed. Public access is not itself a redistribution grant. |
| Activity example | Lee et al., *Molecular Systems Biology* (2024), [DOI](https://doi.org/10.1038/s44320-023-00004-7), Dataset EV6, `Activity landscapes` and `Kinase list`; [article rights statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10883282/) applies [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) to associated research data except where separately specified. | 143-kinase subset, accession mapping and CSV conversion; 2,431 scores verified unchanged within 1e-12. Retain attribution, note the transformation, and respect any separate terms. No separate restriction was apparent in the inspected workbook Info sheet. |
| Phosphorylation example | CPTAC BRCA via LinkedOmicsKB; 105 sample columns. | Review its precise source and applicable terms together with the ten background matrices. No public distribution clearance is asserted. |

### Drug-reference release proposal

For the 937-record merged candidate, retain the ChEMBL CC BY-SA 3.0 Unported source notice, the Reinecke et al. CC BY 4.0 source notice (subject to workbook-specific exceptions), and the FDA labeling provenance. [CC guidance](https://creativecommons.org/course/cc-cert-edu/unit-4-using-cc-licenses-and-cc-licensed-works/4-4-remixing-cc-licensed-work/) permits later versions of BY-SA for applicable adaptations. CC BY-SA 4.0 is proposed for the maintainers' licensable contributions to this integrated resource, subject to final review, not as a replacement for upstream licenses. The maintainers should confirm authority to license their curation and check that the exact file contains no additional incompatible material. The 937-record candidate remains private until approval. See DATA_SOURCES.md Section 4 for the full reference and processing details.

### KLAIC pinned reference acquisition

The four reference files at KLAIC commit `d3dc977a2b31392f05973277e2c46662ac5449ce` match the frozen KinaRank CLI reference manifest exactly. This is evidence of reproducibility, not a blanket data license. In particular, the curated KSR file includes PSP, PTMsigDB and GPS-derived relationships, and the context file includes STRING and Buljan-derived associations. Confirm applicable permissions before enabling the optional acquisition script. The script is not intended to bypass an upstream license or access restriction. Do not redistribute these files under KinaRank's MIT code license. Preserve the relevant upstream attribution and data terms, including any academic/noncommercial and share-alike conditions.

## 4. PhosphoSitePlus attribution

Include the attribution specified by the acquired source file when using relevant PSP-derived data: PhosphoSitePlus® (www.phosphosite.org), created by Cell Signaling Technology, Inc.

Required reference identified by that file: Hornbeck PV et al. PhosphoSitePlus, 2014: mutations, PTMs and recalibrations. *Nucleic Acids Research* 2015;43:D512–D520. [PMID: 25514926](https://pubmed.ncbi.nlm.nih.gov/25514926/).

The source header identifies [CC BY-NC-SA 3.0 Unported](https://creativecommons.org/licenses/by-nc-sa/3.0/). Verify any additional applicable acquisition terms. This attribution is not a substitute for permission where permission is required.

## 5. Release gate

Before publication:

- Preserve original license notices and confirm authority for the proposed KinaRank MIT license.
- Approve each exact data artifact or provide a lawful source-specific acquisition/reconstruction route, with required attribution and checksums. Do not automate downloads that require authorization or acceptance of terms without the user's lawful access.
- Review mixed-source licensing compatibility, including share-alike and noncommercial conditions; assess existing public web-server use as well as the planned CLI release.
- Retain private preparation data outside the Git repository. Do not upload restricted files, intermediate source tables, complete environments, or user job data to GitHub, a release asset, or an alternate public host as a workaround.
- Record acquisition limitations transparently. A checksum manifest documents identity but neither provides download access nor confers a right to redistribute.
- Validate the final packaged installation after the acquisition route and release manifest are established.

A public code-only release may be possible before all data permissions are resolved, but it should accurately state the reference-data prerequisites and any resulting limits on end-to-end reproducibility. The complete public-data release is not yet cleared.

## DreamAI original license documents

The original DreamAI license documents and package
metadata are preserved in [patches/licenses/](../patches/licenses/).

See [patches/README.md](../patches/README.md) for the
upstream version, modified files and license boundaries.
