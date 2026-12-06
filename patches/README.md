# DreamAI source patch

`dreamai-validated.patch` reconstructs the tested DreamAI 0.1.0 source tree from the public upstream repository https://github.com/WangLab-MSSM/DreamAI at commit `7e395b3a662d0ad129abcccfacf4b86a87b618f0`, package subdirectory `Code`. The fixed commit is a verified reconstruction baseline, not a claim about the historical origin of every local modification. The patch and 88-file source manifests were generated and checked on 2026-12-05.

The patch contains the retained changes to `R/Brinn.R`, `R/DreamAI_bagging.R`, `R/main.R` and `R/RegImpute.R`. These include changes to unused imputation/bagging methods as well as runtime compatibility changes. KinaRank calls only the KNN method through `DreamAI(..., k=10, method=c("KNN"), out="Ensemble")`; the KNN calculation statement is unchanged. The patch preserves the exact validated source rather than selectively rewriting it.

The installer excludes platform-specific compiled binaries, project/history files and `.Rbuildignore`, and verifies source files against `environment/dreamai-source-manifest.json`. It downloads upstream sources rather than distributing a precompiled R package.

**License boundary:** this patch contains changes to third-party DreamAI code and is excluded from the root KinaRank MIT license. The upstream package DESCRIPTION declares GPL (>= 2), and some bundled source files carry separate GPL notices. Preserve upstream copyright and applicable license notices. The patch's redistribution terms and the authority to distribute the retained modifications must be confirmed before public release. This notice is not a substitute for any required license text or corresponding-source obligations. See [THIRD_PARTY_NOTICES.md](../docs/THIRD_PARTY_NOTICES.md).

## Upstream license notices

The original license documents and package metadata
from the pinned DreamAI upstream commit are retained
in the `licenses/` directory:

- DreamAI-upstream-LICENSE.txt: Apache License 2.0.
- DreamAI-src-LICENSE.txt: GNU GPL version 3.
- DreamAI-inst-src-LICENSE.txt: GNU GPL version 3.
- DreamAI-DESCRIPTION.txt: GPL (>= 2).

The retained patch modifies four R source files:
Brinn.R, DreamAI_bagging.R, main.R and RegImpute.R.
The patch was reconstructed and verified on 2026-12-05.

All original copyright and applicable license notices
must be retained. The DreamAI patch is excluded from
the KinaRank MIT license.
