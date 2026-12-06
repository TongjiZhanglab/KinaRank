"""Cancer-matched reference cohorts and the original R preprocessing pipeline."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import signal
import threading
import time

import numpy as np
import pandas as pd

from engine.analysis import InputError

ROOT = Path(__file__).resolve().parents[1]
BACKGROUND_ROOT = ROOT / "1.data/bg_cohort_phos_linkedomicskb"
CANCER_TYPES = {name: name for name in ["BRCA", "COAD", "LUAD", "LSCC", "OV",
                                      "CCRCC", "GBM", "HNSCC", "PDAC", "UCEC"]}
SCRIPT = ROOT / "scripts/preprocess_phosphorylation.R"
R_PREPROCESS_TIMEOUT_SECONDS = 900


def background_files(cancer_type, background_root=BACKGROUND_ROOT):
    if cancer_type not in CANCER_TYPES:
        raise InputError("Choose one of " + ", ".join(CANCER_TYPES) + " as the cancer type.")
    files = sorted((Path(background_root) / cancer_type).glob("*.csv"))
    if not files:
        raise InputError("The reference cohort for this cancer type is unavailable.")
    return files


def preprocess_phosphorylation(upload, cancer_type, output_dir, background_root=BACKGROUND_ROOT, progress=None):
    files = background_files(cancer_type, background_root)
    runner = Path(os.environ.get("KINSIGHT_RSCRIPT", ROOT / ".r-env/bin/Rscript"))
    if not runner.is_file():
        raise InputError("The phosphorylation preprocessing environment is not installed.")
    folder = Path(output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    upload_path = folder / "uploaded_phosphorylation.csv"
    upload.to_csv(upload_path)
    started = time.time()
    metadata = {"status": "running", "cancer_type": cancer_type, "min_fraction": .3,
                "nonfinite_site_rule": "Exclude sites containing infinite values before imputation",
                "uploaded_samples": list(upload.columns), "uploaded_sample_count": len(upload.columns),
                "started_at": started, "files": {
                    p.name: {"path": str(p), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in [SCRIPT, upload_path, *files]}}
    lock = ROOT / "environment/r-preprocessing.lock.json"
    if lock.is_file():
        metadata["environment_lock_sha256"] = hashlib.sha256(lock.read_bytes()).hexdigest()
    manifest = folder / "preprocessing.json"
    manifest.write_text(json.dumps(metadata, indent=2))
    with (folder / "preprocessing.log").open("w") as log:
        with subprocess.Popen([str(runner), str(SCRIPT), str(files[0].parent),
                               str(upload_path), str(folder)], stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True,
                              start_new_session=True) as process:

            timed_out = threading.Event()

            def kill_process_group():
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass

            def handle_timeout():
                timed_out.set()
                kill_process_group()

            watchdog = threading.Timer(
                R_PREPROCESS_TIMEOUT_SECONDS,
                handle_timeout
            )
            watchdog.daemon = True
            watchdog.start()

            try:
                for line in process.stdout:
                    log.write(line)
                    log.flush()
                    if progress:
                        if line.startswith("FILTER "): progress(20, "KNN imputation")
                        elif line.startswith("KNN_COMPLETE"): progress(35, "ComBat batch correction")
                        elif line.startswith("COMBAT_COMPLETE"): progress(45, "Batch correction complete")

                returncode = process.wait()

            except BaseException:
                kill_process_group()
                raise

            finally:
                watchdog.cancel()
                watchdog.join()

            if timed_out.is_set():
                log.write(
                    f"TIMEOUT after {R_PREPROCESS_TIMEOUT_SECONDS} seconds\n"
                )
                log.flush()

                metadata.update(
                    status="failed",
                    reason="timeout",
                    timeout_seconds=R_PREPROCESS_TIMEOUT_SECONDS,
                    returncode=returncode,
                    completed_at=time.time(),
                    elapsed_seconds=time.time() - started
                )

                manifest.write_text(json.dumps(metadata, indent=2))

                raise InputError(
                    f"Phosphorylation preprocessing exceeded the "
                    f"{R_PREPROCESS_TIMEOUT_SECONDS}-second time limit. "
                    "Please try a smaller matrix or contact us with the job ID."
                )

    if returncode:
        metadata.update(status="failed", returncode=returncode)
        manifest.write_text(json.dumps(metadata, indent=2))
        import re

        log_text = (folder / "preprocessing.log").read_text(
            encoding="utf-8", errors="replace"
        )

        retained = re.findall(
            r"FILTER background=.*?retained=\s*(\d+)",
            log_text
        )

        if retained and int(retained[-1]) == 0:
            raise InputError(
                "No usable phosphosites remain after reference-cohort "
                "matching and coverage filtering. Check the phosphosite "
                "identifiers and the selected cancer type."
            )

        if "No usable sites or an entirely missing sample after filtering" in log_text:
            raise InputError(
                "Insufficient usable phosphorylation data after filtering. "
                "Please check phosphosite coverage and missing values."
            )

        raise InputError(
            "Phosphorylation preprocessing could not be completed. "
            "Please check your input data or contact us with the job ID."
        )
    batch = pd.read_csv(folder / "sample_batch.csv", dtype=str)
    combined = pd.read_csv(folder / "phos_combat.csv", index_col=0, float_precision="round_trip")
    if list(combined.columns) != batch["sample"].tolist() or not np.isfinite(combined.to_numpy()).all():
        raise InputError("Preprocessing produced invalid sample alignment or non-finite values.")
    metadata.update(status="completed", completed_at=time.time(), elapsed_seconds=time.time()-started,
                    background_sample_count=int(batch.batch.ne("New upload").sum()),
                    cohort_sample_count=len(batch), retained_sites=len(combined),
                    batches=batch.batch.value_counts(sort=False).to_dict())
    manifest.write_text(json.dumps(metadata, indent=2))
    return combined, metadata
