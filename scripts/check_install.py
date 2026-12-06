#!/usr/bin/env python3
"""Check a KinaRank CLI installation without running a scientific analysis."""
import argparse
import importlib.metadata as metadata
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CANCERS = ('BRCA', 'CCRCC', 'COAD', 'GBM', 'HNSCC', 'LSCC', 'LUAD', 'OV', 'PDAC', 'UCEC')


def run(args, **kwargs):
    subprocess.run([str(a) for a in args], check=True, **kwargs)


def check_python(mode):
    if sys.version_info[:2] != (3, 12):
        raise ValueError('The validated Python environment uses Python 3.12 (tested with 3.12.3).')
    filename = 'environment/requirements-activity-linux.lock.txt' if mode == 'activity' else 'environment/requirements-linux.lock.txt'
    expected = {}
    for line in (ROOT / filename).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        match = re.fullmatch(r'([A-Za-z0-9_.-]+)==([^\s]+)', line)
        if not match:
            raise ValueError(f'Unexpected lock entry: {line}')
        name, version = match.groups()
        expected[name] = version
    if not expected:
        raise ValueError('Empty Python dependency lock')
    errors = []
    for name, version in expected.items():
        try:
            actual = metadata.version(name)
        except metadata.PackageNotFoundError:
            actual = 'MISSING'
        if actual != version:
            errors.append(f'{name}: expected {version}, found {actual}')
    if errors:
        raise ValueError('Python dependency mismatch:\n' + '\n'.join(errors))
    print(f'PASS: Python {sys.version.split()[0]}, {len(expected)}/{len(expected)} pinned dependencies', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode', required=True, choices=('activity', 'phosphorylation', 'all'))
    p.add_argument('--cancer', choices=CANCERS, help='Verify only this cancer reference in phosphorylation mode')
    p.add_argument('--examples', action='store_true')
    p.add_argument('--rscript', type=Path, help='Absolute path to R 4.5.3 Rscript')
    p.add_argument('--library', type=Path, help='Dedicated R package library containing the 77 pinned packages')
    p.add_argument('--cache', type=Path, help='Writable R installer cache (defaults to a temporary directory for checking)')
    args = p.parse_args()
    if args.cancer and args.mode != 'phosphorylation':
        p.error('--cancer is only valid for phosphorylation mode')
    if args.mode != 'activity' and not (args.rscript and args.library):
        p.error('Phosphorylation/all checks require --rscript and --library')
    if args.mode == 'activity' and any((args.rscript, args.library, args.cache)):
        p.error('R options are not needed for activity mode')
    try:
        check_python(args.mode)
        cmd = [sys.executable, ROOT / 'scripts/install_reference_data.py', 'verify', '--target', ROOT, '--mode', args.mode]
        if args.cancer:
            cmd += ['--cancer', args.cancer]
        if args.examples:
            cmd += ['--examples']
        run(cmd)
        # Import and load the actual ranking references in a fresh process.
        with tempfile.TemporaryDirectory(prefix='kinarank-install-check-') as tmp:
            env = os.environ.copy()
            env.update(MPLBACKEND='Agg', MPLCONFIGDIR=str(Path(tmp)/'matplotlib'))
            env['PYTHONDONTWRITEBYTECODE'] = '1'
            code = ('from engine.analysis import ReferenceData; '
                    'from engine.result_downloads import serialize_result_table; '
                    'refs=ReferenceData(); '
                    'assert len(refs.accessions)>0; '
                    'assert serialize_result_table([["check"],[1]], "xlsx", "Check").getvalue(); '
                    'print("PASS: ranking reference loading and XLSX export")')
            if args.mode != 'activity':
                code += ('; import engine.activity_integration, engine.phospho_preprocessing, engine.preprocessing_qc; '
                         'import kinase_library; '
                         'assert len(kinase_library.get_kinase_list("ser_thr"))>0; '
                         'print("PASS: phosphorylation modules and Kinase Library")')
            run([sys.executable, '-c', code], cwd=ROOT, env=env)
            if args.mode != 'activity':
                rscript, library = args.rscript.resolve(), args.library.resolve()
                if not rscript.is_file() or not library.is_dir():
                    raise ValueError('Rscript or dedicated library not found')
                cache = args.cache.resolve() if args.cache else Path(tmp)/'r-cache'
                run([sys.executable, ROOT/'scripts/install_r_dependencies.py', 'verify', '--rscript', rscript, '--library', library, '--cache', cache])
        print(f'PASS: KinaRank installation ({args.mode}{", " + args.cancer if args.cancer else ""})', flush=True)
        return 0
    except (OSError, ValueError, subprocess.CalledProcessError) as e:
        print(f'ERROR: {e}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
