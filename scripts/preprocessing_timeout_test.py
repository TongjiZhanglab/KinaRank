#!/usr/bin/env python3
"""Isolated tests for R preprocessing timeout protection."""

import os
import sys
import json
import time
import tempfile
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import pandas as pd
import engine.phospho_preprocessing as pp

from engine.analysis import InputError

RESULTS = []


def check(name, condition, detail=""):
    status = "PASS" if condition else "FAIL"
    RESULTS.append(status)
    print(f"{status} | {name} | {detail}", flush=True)


def fake_runner(path, code):
    path.write_text(
        f"#!{sys.executable}\n" + code,
        encoding="utf-8"
    )
    path.chmod(0o700)
    return path


with tempfile.TemporaryDirectory(
    prefix="kinarank-timeout-test-"
) as directory:

    root = Path(directory)
    background = root / "background"
    cohort = background / "BRCA"
    cohort.mkdir(parents=True)

    (cohort / "reference.csv").write_text(
        "Phosphosite,REF1\nP28482_S1,1.0\n"
    )

    upload = pd.DataFrame(
        {"S1": [1.0]},
        index=["P28482_S1"]
    )

    normal = fake_runner(
        root / "normal_runner",
        """
import sys
from pathlib import Path

folder = Path(sys.argv[-1])

print("FILTER retained=1", flush=True)
print("KNN_COMPLETE", flush=True)
print("COMBAT_COMPLETE", flush=True)

(folder / "sample_batch.csv").write_text(
    "sample,batch\\nS1,New upload\\n"
)

(folder / "phos_combat.csv").write_text(
    "Phosphosite,S1\\nP28482_S1,1.0\\n"
)
"""
    )

    silent = fake_runner(
        root / "silent_runner",
        """
import time
time.sleep(60)
"""
    )

    child = fake_runner(
        root / "child_runner",
        """
import subprocess
import sys

subprocess.Popen([
    sys.executable,
    "-c",
    "import time; time.sleep(60)"
])

print("FILTER retained=1", flush=True)
"""
    )

    failure = fake_runner(
        root / "failure_runner",
        """
import sys
print("FILTER background=1 retained=0", flush=True)
sys.exit(1)
"""
    )

    def run_case(name, runner):
        folder = root / name
        progress = []

        started = time.monotonic()

        with patch.object(
            pp,
            "R_PREPROCESS_TIMEOUT_SECONDS",
            2
        ), patch.dict(
            os.environ,
            {"KINSIGHT_RSCRIPT": str(runner)}
        ):
            try:
                matrix, metadata = pp.preprocess_phosphorylation(
                    upload,
                    "BRCA",
                    folder,
                    background_root=background,
                    progress=lambda p, s: progress.append((p, s))
                )

                success = True
                error = ""

            except InputError as exc:
                success = False
                error = str(exc)

        elapsed = time.monotonic() - started

        metadata = json.loads(
            (folder / "preprocessing.json").read_text()
        )

        log = (
            folder / "preprocessing.log"
        ).read_text()

        return {
            "success": success,
            "error": error,
            "metadata": metadata,
            "progress": progress,
            "elapsed": elapsed,
            "log": log
        }


    print("\n===== NORMAL PREPROCESSING =====")

    result = run_case("normal", normal)

    check(
        "T01 Normal process completes",
        result["success"]
        and result["metadata"]["status"] == "completed"
    )

    check(
        "T02 Progress reporting preserved",
        [p for p, _ in result["progress"]] == [20, 35, 45]
    )


    print("\n===== SILENT PROCESS TIMEOUT =====")

    result = run_case("silent", silent)

    check(
        "T03 Silent process terminated",
        not result["success"]
        and result["elapsed"] < 10,
        f"elapsed={result['elapsed']:.2f}s"
    )

    check(
        "T04 Friendly timeout message",
        "time limit" in result["error"],
        result["error"]
    )

    check(
        "T05 Timeout metadata and log",
        result["metadata"]["status"] == "failed"
        and result["metadata"].get("reason") == "timeout"
        and result["metadata"].get("timeout_seconds") == 2
        and "TIMEOUT" in result["log"]
    )


    print("\n===== CHILD PROCESS TIMEOUT =====")

    result = run_case("child", child)

    check(
        "T06 Child process group terminated",
        not result["success"]
        and result["elapsed"] < 10
        and result["metadata"].get("reason") == "timeout",
        f"elapsed={result['elapsed']:.2f}s"
    )


    print("\n===== ORIGINAL ERROR HANDLING =====")

    result = run_case("failure", failure)

    check(
        "T07 Original error handling preserved",
        not result["success"]
        and "No usable phosphosites" in result["error"]
        and result["metadata"].get("reason") != "timeout"
    )


    print("\n===== POST-TIMEOUT RECOVERY =====")

    result = run_case("normal_again", normal)

    check(
        "T08 Normal calculation after timeout",
        result["success"]
        and result["metadata"]["status"] == "completed"
    )


check(
    "T09 Production timeout remains unchanged",
    pp.R_PREPROCESS_TIMEOUT_SECONDS == 900
)

passed = RESULTS.count("PASS")
failed = RESULTS.count("FAIL")

print("\n===== FINAL TIMEOUT VALIDATION =====")
print("Total:", len(RESULTS))
print("PASS:", passed)
print("FAIL:", failed)

sys.exit(1 if failed else 0)
