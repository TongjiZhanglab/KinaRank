# KinaRank: Beyond Kinase Activity

**Network-informed kinase target prioritization**

[Web server](https://compbiozhanglab.com/kinarank/) · [Tutorial](https://compbiozhanglab.com/kinarank/tutorial) · [Installation](docs/INSTALLATION.md) · [CLI usage](docs/CLI_USAGE.md)

## Overview

KinaRank prioritizes candidate kinases for individual samples by integrating kinase activity with directional signaling influence and network non-bypassability. It complements conventional kinase activity inference with network-informed target prioritization.

| Input mode | Workflow |
| --- | --- |
| Activity | Kinase activity → network analysis → kinase prioritization |
| Phosphorylation | Phosphosite matrix → reference-assisted preprocessing → activity inference → network analysis → kinase prioritization |

## Key features

- Two complementary input modes: kinase activity and quantitative phosphorylation.
- Sample-specific directional signaling influence and network non-bypassability.
- Integration of activity-indicating phosphosites and KLAIC-based activity inference.
- Prioritized kinase candidates, regulatory paths and drug–target annotations.
- Interactive web results and downloadable reports.
- Command-line implementation of the scientific workflow.

## Quick start

### Web server

KinaRank is freely accessible without registration:

**https://compbiozhanglab.com/kinarank/**

Online examples and a detailed tutorial are available. Avoid uploading identifiable or sensitive patient data, and download results before the retention period expires.

### Command-line interface

The validated platform is Ubuntu 24.04 with Python 3.12.3. Phosphorylation mode additionally requires R 4.5.3 and pinned R dependencies.

```bash
python kinarank.py --help
```

**Reference data availability:** Third-party reference datasets are not bundled, and a complete public acquisition route for the frozen reference snapshot is not yet available. Local execution requires the appropriate reference files obtained under their applicable terms. Users without these files can use the hosted web server.

This repository contains the command-line implementation, not a deployment package for the hosted web service.

See the [installation guide](docs/INSTALLATION.md) for full setup instructions.

## Documentation

| Document | Description |
| --- | --- |
| [Installation](docs/INSTALLATION.md) | Python, R and reference data setup |
| [CLI usage](docs/CLI_USAGE.md) | Workflow, example datasets, input formats and outputs |
| [Reproducibility](docs/REPRODUCIBILITY.md) | Validation records, environments and limitations |
| [Data sources](docs/DATA_SOURCES.md) | Reference data provenance and processing |
| [Third-party notices](docs/THIRD_PARTY_NOTICES.md) | Software and data licensing boundaries |

## Scientific scope

Candidate rankings and drug–target annotations support hypothesis generation and experimental follow-up. They do not establish causal dependency, treatment efficacy or clinical recommendations.

## License and citation

The MIT license in this repository applies to original KinaRank software for which the copyright holders have licensing authority. Third-party software, including KLAIC and DreamAI patches, retains its own terms and attribution. Reference and example data are excluded from the MIT grant. See [LICENSE](LICENSE), [THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md) and [patches/README.md](patches/README.md).

A software citation record is provided in [CITATION.cff](CITATION.cff). The listed software authors are Menghuan Zhang, Yizhi Zhang and Yong Zhang. A formal software release version and manuscript DOI are not yet specified. Cite the applicable upstream methods and databases as well.

## Contact

Prof. Yong Zhang  
School of Life Sciences and Technology, Tongji University, Shanghai, China  
Email: yzhang@tongji.edu.cn

For technical questions, include the input mode, software version, relevant error message and a minimal non-sensitive example where possible. Do not post private inputs, job IDs or patient data in public issues.
