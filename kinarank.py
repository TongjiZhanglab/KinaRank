#!/usr/bin/env python3
"""KinaRank CLI: reuse the scientific engine without the web application."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CANCERS = ('BRCA', 'COAD', 'LUAD', 'LSCC', 'OV', 'CCRCC', 'GBM', 'HNSCC', 'PDAC', 'UCEC')


def sha256(path):
    with Path(path).open('rb') as handle:
        digest = hashlib.sha256()
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + '\n', encoding='utf-8')


def write_table(path, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        csv.writer(handle, delimiter='\t' if path.suffix == '.tsv' else ',').writerows(rows)


def combined_rows(result, exporter):
    header = exporter({})[0]
    yield header
    for patient in result['patients']:
        report = result['reports'].get(patient['id'])
        if report is not None:
            yield from exporter(report)[1:]


def progress(percent, label):
    print(f'[{percent:3.0f}%] {label}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path, help='UTF-8 CSV or TSV matrix')
    parser.add_argument('--mode', required=True, choices=('activity', 'phosphorylation'))
    parser.add_argument('--cancer', choices=CANCERS, help='Required for phosphorylation mode')
    parser.add_argument('--output', required=True, type=Path, help='New output directory; must not exist')
    parser.add_argument('--xlsx', action='store_true', help='Also export Excel workbooks')
    args = parser.parse_args()
    if (args.mode == 'phosphorylation') != (args.cancer is not None):
        parser.error('--cancer is required for phosphorylation mode only')
    if not args.input.is_file():
        parser.error(f'Input file not found: {args.input}')
    if args.output.exists() or args.output.is_symlink():
        parser.error('Output directory already exists; choose a new directory')
    os.environ.setdefault('MPLBACKEND', 'Agg')
    os.umask(0o077)
    args.output.mkdir(parents=True, mode=0o700, exist_ok=False)
    out = args.output.resolve()
    started = time.time()
    meta = {'status': 'running', 'input_type': args.mode, 'input_filename': args.input.name, 'started_at': started}
    try:
        meta['input_sha256'] = sha256(args.input)
        write_json(out / 'run_metadata.json', meta)
        with tempfile.TemporaryDirectory(prefix='kinarank-cli-') as work:
            work = Path(work)
            os.environ.setdefault('MPLCONFIGDIR', str(work / 'matplotlib'))
            from engine.analysis import (ReferenceData, read_activity, run_analysis, ranking_rows,
                                  metadata_csv, network_metrics_rows, path_level_rows,
                                  target_prioritization_rows, pairwise_influence)
            from engine.patient_network_rerank import ACTIVITY_THRESHOLD, TOP_N
            progress(3, 'Loading reference data')
            refs = ReferenceData()
            files = {'network': refs.network_path, 'kinome': refs.kinome_path,
                     'drug_targets': ROOT / '1.data/drug_targets/fda_pki_kinase_target_merged.csv',
                     'calculation_engine': ROOT / 'engine/kinase_network_metrics.py',
                     'ranking_engine': ROOT / 'engine/patient_network_rerank.py',
                     'analysis': ROOT / 'engine/analysis.py'}
            meta['files'] = {name: {'path': str(path), 'sha256': sha256(path)} for name, path in files.items()}
            threshold = 0.0 if args.mode == 'activity' else ACTIVITY_THRESHOLD
            meta['parameters'] = {'lmax': 3, 'sign_mode': 'all', 'normalization': 'maxabs',
                                  'activity_threshold': threshold, 'top_n': TOP_N, 'weights': [0.3, 0.6, 0.1]}
            raw = args.input.read_bytes()
            source = None
            if args.mode == 'activity':
                activity, skipped = read_activity(raw, args.input.name, refs)
                meta.update(input_shape=list(activity.shape), skipped_accessions=skipped)
            else:
                import pandas as pd
                from engine.activity_integration import read_phosphorylation, infer_integrated_activity
                from engine.phospho_preprocessing import preprocess_phosphorylation
                from engine.preprocessing_qc import generate_preprocessing_qc
                if 'KINSIGHT_RSCRIPT' not in os.environ and not (ROOT / '.r-env/bin/Rscript').is_file():
                    runner = shutil.which('Rscript')
                    if runner:
                        os.environ['KINSIGHT_RSCRIPT'] = runner
                upload = read_phosphorylation(raw, args.input.name)
                del raw
                samples = list(upload.columns)
                meta.update(input_shape=list(upload.shape), cancer_type=args.cancer)
                progress(8, 'Reference cohort integration and preprocessing')
                pre = work / 'preprocessing'
                try:
                    processed, meta['preprocessing'] = preprocess_phosphorylation(upload, args.cancer, pre, progress=progress)
                finally:
                    if (pre / 'preprocessing.log').is_file():
                        shutil.copyfile(pre / 'preprocessing.log', out / 'preprocessing.log')
                progress(50, 'Generating preprocessing QC')
                meta['preprocessing_qc'] = generate_preprocessing_qc(pre)
                for ext in ('pdf', 'png', 'svg'):
                    name = f'preprocessing_qc.{ext}'
                    if (pre / name).is_file():
                        shutil.copyfile(pre / name, out / name)
                activity, meta['activity_integration'] = infer_integrated_activity(processed, work / 'integration', progress=progress)
                meta['activity_shape'] = list(activity.shape)
                activity = activity.loc[:, samples].dropna(how='all')
                source = pd.read_csv(work / 'integration/activity_source.csv', index_col=0, keep_default_na=False)
                source = source.loc[activity.index, samples]
                activity.to_csv(out / 'kinase_activity.csv', index_label='UniProtID')
                source.to_csv(out / 'kinase_activity_source.csv', index_label='UniProtID')
            progress(88, 'Sample-specific network analysis and re-ranking')
            result = run_analysis(activity, refs, activity_threshold=threshold)
            for report in result['reports'].values():
                report['input_type'] = args.mode
                for diagnostic in report.get('bypass_analysis', {}).get('deletions', {}).values():
                    diagnostic['provenance'].update(input_sha256=meta['input_sha256'], network_sha256=meta['files']['network']['sha256'])
            result['input_type'] = args.mode
            progress(96, 'Exporting scientific results')
            rankings = ranking_rows(result, args.mode)
            write_table(out / 'kinase_ranking.csv', rankings)
            (out / 'sample_summary.csv').write_text(metadata_csv(result, args.mode), encoding='utf-8')
            write_table(out / 'network_metrics.csv', combined_rows(result, network_metrics_rows))
            path_export = lambda report: path_level_rows(report, refs.accessions)
            write_table(out / 'regulatory_paths.tsv', combined_rows(result, path_export))
            target_export = lambda report: target_prioritization_rows(report, args.mode)
            write_table(out / 'target_prioritization.csv', combined_rows(result, target_export))
            write_json(out / 'pairwise_influence.json', {sample: pairwise_influence(report) for sample, report in result['reports'].items()})
            if args.xlsx:
                from engine.result_downloads import serialize_result_table, serialize_kinase_activity
                (out / 'kinase_ranking.xlsx').write_bytes(serialize_result_table(rankings, 'xlsx', 'Kinase prioritization').getvalue())
                if source is not None:
                    (out / 'kinase_activity.xlsx').write_bytes(serialize_kinase_activity(activity, source).getvalue())
            meta.update(status='completed', completed_at=time.time(), elapsed_seconds=time.time()-started,
                        reports=len(result['reports']), candidates=len(rankings)-1, output_activity_shape=list(activity.shape))
            result['calculation'] = meta
            write_json(out / 'result.json', result)
            write_json(out / 'run_metadata.json', meta)
        progress(100, f'Complete: {meta["reports"]} reports, {meta["candidates"]} candidate records')
        print(f'Output: {out}')
        return 0
    except Exception as error:
        meta.update(status='failed', error=str(error), completed_at=time.time(), elapsed_seconds=time.time()-started)
        write_json(out / 'run_metadata.json', meta)
        print(f'ERROR: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
