"""Phosphosite validation and fresh activity-site/KLAIC integration."""
import csv
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from engine.analysis import InputError
from engine import integrate_kinase_activity as integration

ROOT = Path(__file__).resolve().parents[1]
PARAMETERS = {"library": "KL90", "context_filter": "string700", "minsize": 5,
              "deviation": "leave-one-out site median", "row_zscore_ddof": 1,
              "priority": "activity-site over KLAIC", "site_format": "UniProtID_RsdPosition"}


def canonical_site(value):
    value = str(value).strip().replace(":", "_")
    match = re.fullmatch(r"([A-Za-z0-9]+(?:-\d+)?)_([STYsty])([1-9]\d*)", value)
    if not match:
        raise InputError(f"Invalid phosphosite ID {value!r}. Use UniProtID_RsdPosition, e.g. P31749_S473.")
    return f"{match[1].upper()}_{match[2].upper()}{match[3]}"


def normalize_phosphorylation(matrix, min_samples=2):
    if matrix.empty or len(matrix.columns) < min_samples:
        raise InputError(f"Provide at least {min_samples} sample column(s) in the phosphorylation matrix.")
    matrix = matrix.copy()
    matrix.index = pd.Index([canonical_site(x) for x in matrix.index])
    matrix.columns = matrix.columns.astype(str)
    if matrix.index.has_duplicates:
        raise InputError("Duplicate phosphosites after normalization to UniProtID_RsdPosition.")
    if matrix.columns.has_duplicates or any(not x.strip() for x in matrix.columns):
        raise InputError("Sample identifiers must be nonempty and unique.")
    try:
        matrix = matrix.apply(pd.to_numeric, errors="raise").astype(float)
    except (ValueError, TypeError) as error:
        raise InputError("Phosphorylation values must be numeric; use empty cells or NA for missing values.") from error
    if np.isinf(matrix.to_numpy()).any() or not matrix.notna().any().any():
        raise InputError("Include finite phosphorylation values; infinite or entirely missing matrices are not supported.")
    return matrix


def read_phosphorylation(raw, filename):
    extension = Path(filename).suffix.lower()
    if extension not in {".csv", ".tsv"}:
        raise InputError("Upload a processed phosphorylation matrix as CSV or TSV.")
    try:
        text = raw.decode("utf-8-sig")
        delimiter = "\t" if extension == ".tsv" else ","
        records = list(csv.reader(io.StringIO(text, newline=""), delimiter=delimiter, strict=True))
        if not records or len(records[0]) < 2:
            raise InputError("Include a phosphosite column and at least one sample column.")
        header, records = records[0], [r for r in records[1:] if r and any(x.strip() for x in r)]
        if any(len(r) != len(header) for r in records):
            raise InputError("Every phosphorylation matrix row must have the same number of columns as the header.")
        matrix = pd.DataFrame([r[1:] for r in records], index=[r[0] for r in records], columns=header[1:])
        matrix = matrix.replace({"": np.nan, "NA": np.nan, "NaN": np.nan})
    except (UnicodeDecodeError, csv.Error) as error:
        raise InputError("Read the processed phosphorylation matrix as UTF-8 CSV or TSV.") from error
    return normalize_phosphorylation(matrix, min_samples=1)


def resource_manifest():
    import importlib.util

    paths = {"adapter": Path(__file__), "integration": ROOT / "engine/integrate_kinase_activity.py",
             "activity_sites": integration.ACT_SITE_PATH, "kinome": integration.KINOME_PATH,
             "klaic_pipeline": ROOT / "engine/klaic/pipeline.py",
             "klaic_functions": ROOT / "engine/klaic/functions.py",
             "klaic_batch_adapter": ROOT / "engine/klaic/batch_scoring.py"}
    paths.update({"klaic_" + p.name: p for p in (ROOT / "engine/klaic/data").iterdir() if p.is_file()})
    package = importlib.util.find_spec("kinase_library")
    if package is not None:
        database = Path(package.origin).parent / "databases"
        references = [*database.glob("matrices/*/*matrices.tsv"),
                      database / "matrices/ser_thr/st_favorability.tsv",
                      database / "kinase_data/kinome_information.tsv",
                      *database.glob("substrates/ochoa/scored_phosprots/*.parquet")]
        paths.update({"kinase_library_" + str(p.relative_to(database)): p for p in references if p.is_file()})
    return {name: {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
            for name, path in paths.items()}


def infer_integrated_activity(phos, output_dir, workers=1, progress=None):
    """Actually compute both layers, retaining raw scores, sources and KSR evidence."""
    from threadpoolctl import threadpool_limits
    import importlib.metadata
    import time

    phos = normalize_phosphorylation(phos)
    folder = Path(output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    import os
    os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.runtime/matplotlib'))
    from engine.klaic import batch_scoring
    started = time.time()
    metadata = {"status": "running", "started_at": started, "parameters": PARAMETERS,
                "input_shape": list(phos.shape), "resources": resource_manifest(),
                "kinase_library_version": importlib.metadata.version("kinase-library"),
                "software": {name: importlib.metadata.version(name) for name in ['numpy', 'pandas', 'scipy', 'pyarrow', 'gseapy']},
                "scoring": "Official Substrate.score + official PhosphoProteomics.percentile; read-only reference getters memoized"}
    (folder / "integration.json").write_text(json.dumps(metadata, indent=2))
    phos.to_parquet(folder / "phosphorylation.parquet")
    kinases = integration.load_kinome(integration.KINOME_PATH)
    sites = integration.load_activity_sites(integration.ACT_SITE_PATH, kinases)
    if progress: progress(60, "Activity-indicating site inference")
    asite = integration.activity_from_sites_observed(phos, sites, kinases)
    expr = folder / "klaic_input.tsv"
    integration.write_klaic_expr(phos, expr)
    if progress: progress(65, "KLAIC kinase activity inference")
    with threadpool_limits(limits=1):
        result = batch_scoring.run_klaic(expr, library="KL90", context_filter="string700", minsize=5)
    substrate = result.activity
    if substrate is None:
        substrate = pd.DataFrame(columns=sorted(phos.columns), dtype=float)
    if progress: progress(80, "Kinase activity standardization and integration")
    activity, source = integration.integrate_asite_over_substrate(asite, substrate, kinases)
    if not activity.notna().any().any():
        raise InputError("No usable kinase activity could be inferred from this processed matrix.")
    asite.to_parquet(folder / "activity_site_raw.parquet")
    substrate.to_parquet(folder / "klaic_raw.parquet")
    result.ksr_library.to_parquet(folder / "klaic_ksr.parquet", index=False)
    result.kl_errors.to_csv(folder / "klaic_site_errors.csv", index=False)
    activity.to_parquet(folder / "integrated_activity.parquet")
    source.to_csv(folder / "activity_source.csv")
    metadata.update(status="completed", completed_at=time.time(), elapsed_seconds=time.time() - started,
                    output_shape=list(activity.shape), klaic_site_errors=len(result.kl_errors),
                    batch_verification=result.batch_verification,
                    klaic_sites=result.kl_ksr.target.nunique(),
                    input_sha256=hashlib.sha256((folder / "phosphorylation.parquet").read_bytes()).hexdigest())
    (folder / "integration.json").write_text(json.dumps(metadata, indent=2))
    return activity, metadata
