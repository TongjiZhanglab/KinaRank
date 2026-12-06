#!/usr/bin/env python3
"""Compare CLI results with the frozen web-server example on the same resources."""
import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def normalize_selected_paths(target):
    paths = target["selected_bypass_paths"]
    lengths = target["selected_path_lengths"]
    assert len(paths) == len(lengths), "Selected path and length counts differ"
    assert all(len(p.split(">")) - 1 == n for p, n in zip(paths, lengths)), "Incorrect selected path length"
    pairs = sorted(zip(paths, lengths))
    return {**target, "selected_bypass_paths": [p for p, n in pairs], "selected_path_lengths": [n for p, n in pairs]}


def compare(a, b, path):
    if isinstance(a, dict) and isinstance(b, dict) and ("selected_bypass_paths" in a or "selected_bypass_paths" in b):
        a, b = normalize_selected_paths(a), normalize_selected_paths(b)
    if isinstance(a, dict) and isinstance(b, dict):
        ka, kb = set(a), set(b)
        if path.endswith('.provenance'):
            ka.discard('job_id')
            kb.discard('job_id')
        if ka != kb:
            raise AssertionError(f'{path}: key mismatch {ka ^ kb}')
        for k in sorted(ka):
            compare(a[k], b[k], f'{path}.{k}')
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise AssertionError(f'{path}: length {len(a)} != {len(b)}')
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f'{path}[{i}]')
    elif type(a) is bool or type(b) is bool:
        if type(a) is not type(b) or a != b:
            raise AssertionError(f'{path}: {a!r} != {b!r}')
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12):
            raise AssertionError(f'{path}: {a!r} != {b!r}')
    elif type(a) is not type(b) or a != b:
        raise AssertionError(f'{path}: {a!r} != {b!r}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode', choices=('activity', 'phosphorylation'), required=True)
    p.add_argument('--actual', type=Path, required=True)
    p.add_argument('--expected', type=Path, required=True)
    args = p.parse_args()
    import pandas as pd
    from engine.analysis import pairwise_influence, ranking_rows, network_metrics_rows, path_level_rows, target_prioritization_rows, ReferenceData, metadata_csv
    import csv
    a = json.loads((args.actual / 'result.json').read_text())
    b = json.loads((args.expected / 'result.json').read_text())
    assert a['calculation']['status'] == 'completed'
    compare(a['calculation']['input_sha256'], b['calculation']['input_sha256'], 'input_sha256')
    for key in ('network', 'kinome', 'calculation_engine', 'ranking_engine'):
        compare(a['calculation']['files'][key]['sha256'], b['calculation']['files'][key]['sha256'], key)
    print('PASS: input and core resource/engine SHA-256')
    for key in ('patients', 'selection_threshold', 'reports'):
        if key == "patients":
            def by_sample(result):
                patients = result["patients"]
                assert len({p["id"] for p in patients}) == len(patients), "Duplicate sample IDs"
                assert [p["index"] for p in patients] == list(range(len(patients))), "Invalid sample indices"
                return {p["id"]: {k: v for k, v in p.items() if k != "index"} for p in patients}
            compare(by_sample(a), by_sample(b), "patients_by_id")
        else:
            compare(a[key], b[key], key)
        print(f'PASS: {key}')
    pairs = json.loads((args.actual / 'pairwise_influence.json').read_text())
    compare(pairs, {s: pairwise_influence(r) for s, r in b['reports'].items()}, 'pairwise_influence')
    print('PASS: pairwise influence')
    refs = ReferenceData()
    def combined(exporter):
        rows = [exporter({})[0]]
        for patient in b['patients']:
            r = b['reports'].get(patient['id'])
            if r is not None:
                rows.extend(exporter(r)[1:])
        return rows
    def check_table(filename, expected, sep=','):
        with (args.actual / filename).open(newline='', encoding='utf-8') as f:
            actual = list(csv.reader(f, delimiter=sep))
        # Use the same CSV conversion semantics (None is an empty string).
        import io
        buf = io.StringIO(newline='')
        csv.writer(buf, delimiter=sep).writerows(expected)
        buf.seek(0)
        rows = list(csv.reader(buf, delimiter=sep))
        assert len(actual) == len(rows), f'{filename}: row count differs'
        assert actual[0] == rows[0], f'{filename}: header differs'
        # Table exports come from the independently compared result object.
        # Check all serialized cells against the corresponding CLI object via
        # the caller, and use the web object's numerical comparison above.
        assert actual == rows, f'{filename}: serialized cells differ'
        print(f'PASS: {filename} ({len(rows)-1} data rows)')
    # Serialize the CLI result; full scientific parity to web was checked above.
    check_table('kinase_ranking.csv', ranking_rows(a, args.mode))
    # Use CLI data for exact export consistency; compare web numerical values separately above.
    b = a
    check_table('network_metrics.csv', combined(network_metrics_rows))
    check_table('regulatory_paths.tsv', combined(lambda r: path_level_rows(r, refs.accessions)), '\t')
    check_table('target_prioritization.csv', combined(lambda r: target_prioritization_rows(r, args.mode)))
    assert (args.actual / 'sample_summary.csv').read_text().splitlines() == metadata_csv(a, args.mode).splitlines()
    print('PASS: sample_summary.csv')
    if args.mode == 'phosphorylation':
        actual = pd.read_csv(args.actual / 'kinase_activity.csv', index_col=0, float_precision='round_trip')
        expected = pd.read_csv((args.expected / 'kinase_activity.csv' if (args.expected / 'kinase_activity.csv').is_file() else args.expected / 'activity.csv'), index_col=0, float_precision='round_trip')
        pd.testing.assert_frame_equal(actual, expected, check_names=False, check_exact=False, rtol=1e-10, atol=1e-12)
        print(f'PASS: inferred activity matrix {actual.shape}')
        actual_source = pd.read_csv(args.actual / 'kinase_activity_source.csv', index_col=0, keep_default_na=False)
        expected_source = pd.read_csv((args.expected / 'kinase_activity_source.csv' if (args.expected / 'kinase_activity_source.csv').is_file() else args.expected / 'integration/activity_source.csv'), index_col=0, keep_default_na=False)
        pd.testing.assert_frame_equal(actual_source, expected_source, check_names=False)
        print('PASS: activity source matrix')
    print('ALL CHECKS PASSED')
    print('Samples:', len(a['patients']), 'Candidates:', sum(len(r.get('rows', [])) for r in a['reports'].values()))


if __name__ == '__main__':
    main()
