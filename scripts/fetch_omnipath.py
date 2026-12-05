#!/usr/bin/env python3
"""Retrieve the validated academic OmniPath reference; reject content drift."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import sys
import tempfile
from urllib.request import urlopen

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REL = '1.data/OmniPath/omnipath_interactions.parquet'
URL = 'https://omnipathdb.org/interactions?datasets=omnipath&organisms=9606&fields=sources,references,curation_effort&license=academic'
EXPECTED_ROWS = 86189
EXPECTED_SHA = '9de445bafadbe9b259be327954309dee3a00933fb71f8c744a97c7e86b113208'
BOOL = ['is_directed','is_stimulation','is_inhibition','consensus_direction','consensus_stimulation','consensus_inhibition']
RAW = ['source','target',*BOOL,'sources','references','curation_effort']
COLS = RAW + ['n_sources','n_primary_sources','n_references','references_stripped']
TEXT = ['source','target','sources','references','references_stripped']
INT = ['curation_effort','n_sources','n_primary_sources','n_references']


def tokens(value):
    if pd.isna(value):
        return []
    return [x.strip() for x in str(value).split(';') if x.strip()]


def normalize(value):
    return ';'.join(sorted(tokens(value)))


def canonical(df):
    if list(df.columns) != COLS:
        raise ValueError('Unexpected OmniPath schema')
    df = df.copy()
    for col in ['sources','references','references_stripped']:
        df[col] = df[col].map(normalize)
    return df.sort_values(COLS).reset_index(drop=True)


def content_sha(df):
    return hashlib.sha256(df.to_csv(index=False, lineterminator='\n').encode('utf-8')).hexdigest()


def validate_canonical(df):
    if df.shape != (EXPECTED_ROWS, len(COLS)) or list(df.columns) != COLS:
        raise ValueError(f'Unexpected OmniPath shape/schema: {df.shape}')
    if any(str(df[c].dtype) != 'bool' for c in BOOL) or any(str(df[c].dtype) != 'int64' for c in INT):
        raise ValueError('Unexpected OmniPath numeric or boolean types')
    if any(df[c].isna().any() or not df[c].map(lambda x: isinstance(x,str)).all() for c in TEXT):
        raise ValueError('Unexpected missing or non-string OmniPath text fields')
    if not df.equals(canonical(df)):
        raise ValueError('Reconstructed OmniPath must retain the validated canonical row and evidence order')
    actual = content_sha(df)
    if actual != EXPECTED_SHA:
        raise ValueError(f'OmniPath content changed: expected {EXPECTED_SHA}, found {actual}. Do not substitute a new network; obtain the authorized validated snapshot.')
    return actual


def verify_parquet(path):
    return validate_canonical(pd.read_parquet(path))


def reconstruct(raw):
    df = pd.read_csv(raw, sep='\t', dtype=str, keep_default_na=False)
    if list(df.columns) != RAW or len(df) != EXPECTED_ROWS:
        raise ValueError(f'Unexpected API schema or row count: {df.shape}')
    for col in BOOL:
        mapped = df[col].str.strip().str.lower().map({'true':True,'1':True,'t':True,'false':False,'0':False,'f':False})
        if mapped.isna().any():
            raise ValueError(f'Invalid boolean: {col}')
        df[col] = mapped.astype(bool)
    df['curation_effort'] = pd.to_numeric(df['curation_effort'], errors='raise').astype('int64')
    df['n_sources'] = df['sources'].map(lambda s: len(set(tokens(s))))
    df['n_primary_sources'] = df['sources'].map(lambda s: len({x for x in tokens(s) if '_' not in x}))
    df['references_stripped'] = df['references'].map(lambda s: ';'.join(sorted({x.split(':')[-1] for x in tokens(s)})))
    df['n_references'] = df['references_stripped'].map(lambda s: len(tokens(s)))
    df = canonical(df[COLS])
    validate_canonical(df)
    return df


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--target', type=Path, default=ROOT, help='KinaRank installation root')
    p.add_argument('--input-tsv', type=Path, help='Use a lawfully obtained local API response instead of downloading')
    p.add_argument('--verify-only', action='store_true', help='Check the reconstructed canonical Parquet without downloading')
    args = p.parse_args()
    if args.verify_only and args.input_tsv:
        p.error('--verify-only cannot be combined with --input-tsv')
    root = args.target.resolve()
    dst = root
    for part in Path(REL).parts:
        dst /= part
        if dst.is_symlink():
            raise ValueError(f'Refusing symlink destination: {dst}')
    if args.verify_only or dst.exists():
        sha = verify_parquet(dst)
        print(f'PASS: existing canonical OmniPath; {EXPECTED_ROWS} records; SHA256 {sha}')
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.omnipath-', dir=dst.parent) as tmp:
        tmp = Path(tmp)
        raw = args.input_tsv
        if raw is None:
            raw = tmp/'api.tsv'
            with urlopen(URL, timeout=120) as src, raw.open('wb') as out:
                shutil.copyfileobj(src, out)
        print('Raw API SHA256:', hashlib.sha256(raw.read_bytes()).hexdigest())
        df = reconstruct(raw)
        print(f'PASS: {EXPECTED_ROWS} rows, 15 fields, canonical SHA256 {EXPECTED_SHA}')
        candidate = tmp/'network.parquet'
        df.to_parquet(candidate, index=False)
        verify_parquet(candidate)
        os.link(candidate, dst)  # do not overwrite an existing reference
    print('PASS: Parquet round-trip; installed', dst)


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
