#!/usr/bin/env python3
"""Install or verify a licensed, locally obtained KinaRank reference snapshot.

No network requests. No package installation, pickle loading, or production edits.
The prepare command is for maintainers only; install/verify are for CLI users.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PRODUCTION_MANIFEST = ROOT / 'environment/reference-data-manifest.json'
RELEASE_MANIFEST = ROOT / 'environment/reference-data-release-manifest.json'
OMNIPATH = '1.data/OmniPath/omnipath_interactions.parquet'
KINOME = '1.data/human_kinome/final_human_protein_kinase_with_anno.xlsx'
KINOME_ORIGINAL = '537536c5c712fe80956f119855cd4e0346bcc56ea080e4531afbc0ecf4b12413'
KINOME_RELEASE = '2fcd3ce844b5e18efb2f2a92ec6802f1f7f4a5040a509cf57ead77b0165288d1'
KINOME_CANONICAL = '7e0cc8f68f825ebba19e9401d799b949bbe645504ef8afceea3caf0ccdcaea2d'
DRUG = '1.data/drug_targets/fda_pki_kinase_target_merged.csv'
CURATED = 'engine/klaic/data/curated_lib.csv'
DRUG_ORIGINAL = '9237e6ad81f6e041579789a7da43c86df104b1bb26a8d5edaa13e61a3854ff5a'
DRUG_RELEASE = '68f9978e82d2fe9ba0dbc99c495cc3c72845a47cf2abd0fe4eba811c02d630a9'
KSR_ORIGINAL = 'ed458eda9d1d855b673203005d784230cff537f8cf83f58d3b26abf6e50f66d2'
KSR_RELEASE = '153d15ff6e9eb506cde50b3034b3909ee4cd01746bc4b246dbaa8ca5113cccb7'
CANCERS = ('BRCA','CCRCC','COAD','GBM','HNSCC','LSCC','LUAD','OV','PDAC','UCEC')
CORE = {KINOME, OMNIPATH, DRUG}
PHOS = {'1.data/human_kinome/activity_indicating_sites.csv', CURATED,
        'engine/klaic/data/string700.pkl',
        'engine/klaic/data/uniprot_human_protein_fasta.pkl',
        'engine/klaic/data/kl_kinase_gname2uid.pkl'}
COHORTS = {c: f'1.data/bg_cohort_phos_linkedomicskb/{c}/{c}.csv' for c in CANCERS}
EXAMPLES = {'activity':'1.data/examples/example_activity_df.csv',
            'phosphorylation':'1.data/examples/example_phos_df.csv'}
EXPECTED = CORE | PHOS | set(COHORTS.values()) | set(EXAMPLES.values())


def sha_bytes(data):
    return hashlib.sha256(data).hexdigest()


def fingerprint(path):
    if not path.is_file():
        raise ValueError(f'Missing reference file: {path}')
    with path.open('rb') as handle:
        h = hashlib.file_digest(handle, 'sha256').hexdigest() if hasattr(hashlib, 'file_digest') else None
        if h is None:
            digest = hashlib.sha256()
            for chunk in iter(lambda: handle.read(1024 * 1024), b''):
                digest.update(chunk)
            h = digest.hexdigest()
    return {'bytes': path.stat().st_size, 'sha256': h}


def read_manifest(path):
    """Accept grouped records or a list of records; require the exact audited paths."""
    raw = json.loads(path.read_text(encoding='utf-8'))
    records = {}
    def walk(obj):
        if isinstance(obj, dict):
            if {'path','bytes','sha256'} <= obj.keys():
                p = obj['path']
                if not isinstance(p, str) or p not in EXPECTED or p in records:
                    raise ValueError(f'Unexpected or duplicate manifest path: {p!r}')
                if type(obj['bytes']) is not int or obj['bytes'] <= 0 or not re.fullmatch('[0-9a-f]{64}', obj['sha256']):
                    raise ValueError(f'Invalid manifest metadata: {p}')
                records[p] = dict(obj)
            else:
                for value in obj.values():
                    walk(value)
        elif isinstance(obj, list):
            for value in obj:
                walk(value)
    walk(raw)
    if records.keys() != EXPECTED:
        raise ValueError(f'Manifest must describe exactly the 20 audited paths; missing: {sorted(EXPECTED-records.keys())}')
    return records


def check(path, record, *, allow_reconstructed=False):
    actual = fingerprint(path)
    if any(actual[k] != record[k] for k in ('bytes','sha256')):
        if allow_reconstructed and record.get('path') == OMNIPATH:
            from fetch_omnipath import verify_parquet
            sha = verify_parquet(path)
            print(f'PASS: canonical OmniPath content SHA256 {sha}')
            return actual
        raise ValueError(f'Checksum/size mismatch: {path}; expected {record["sha256"]}, observed {actual["sha256"]}')
    return actual


def safe_destination(root, rel):
    parts = PurePosixPath(rel).parts
    p = root
    for part in parts:
        p = p / part
        if p.is_symlink():
            raise ValueError(f'Refusing symlink destination: {p}')
    if not p.resolve().is_relative_to(root.resolve()):
        raise ValueError(f'Unsafe destination: {p}')
    return p


def publish_file(dst, record, *, src=None, data=None, allow_reconstructed=False):
    """Verify a temporary file, then create without overwriting any destination."""
    if dst.exists():
        check(dst, record, allow_reconstructed=allow_reconstructed)
        return 'EXISTS'
    dst.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix='.reference-', dir=dst.parent)
    os.close(fd)
    temp = Path(name)
    try:
        if data is not None:
            temp.write_bytes(data)
        else:
            shutil.copyfile(src, temp)
        check(temp, record, allow_reconstructed=allow_reconstructed)
        # Hard link creation is atomic and fails if another process created dst.
        os.link(temp, dst)
    finally:
        temp.unlink(missing_ok=True)
    return 'INSTALLED'


def prepare(args):
    production = args.production.resolve()
    private = args.private.resolve()
    if private == production or private.is_relative_to(production) or production.is_relative_to(private) or private == ROOT or private.is_relative_to(ROOT) or ROOT.is_relative_to(private):
        raise ValueError('Private reference root must be separate from production and source repository')
    records = read_manifest(args.production_manifest)
    if (records[DRUG]['sha256'] != DRUG_ORIGINAL or records[CURATED]['sha256'] != KSR_ORIGINAL
            or records[KINOME]['sha256'] != KINOME_ORIGINAL):
        raise ValueError('Original manifest does not match the audited production snapshot')
    for rel, record in sorted(records.items()):
        check(production / rel, record)
    print('PASS: all 20 original production files verified')
    candidate = safe_destination(private, DRUG)
    drug = fingerprint(candidate)
    if drug['sha256'] != DRUG_RELEASE:
        raise ValueError('Trimmed drug candidate does not match the validated SHA-256')
    curated = (production / CURATED).read_bytes().rstrip(b'\n') + b'\n'
    if sha_bytes(curated) != KSR_RELEASE:
        raise ValueError('Canonical curated CSV does not match the validated SHA-256')
    # Accept the exact, already validated two-column candidate. Do not regenerate
    # the workbook: XLSX metadata can change the byte-level fingerprint.
    kinome_candidate = args.kinome_candidate.resolve()
    kinome = fingerprint(kinome_candidate)
    if kinome != {'bytes': 17102, 'sha256': KINOME_RELEASE}:
        raise ValueError('Minimal kinome candidate does not match the validated XLSX')
    import pandas as pd
    cols = ['UniprotID', 'Gene Names']
    table = pd.read_excel(kinome_candidate)
    original_table = pd.read_excel(production / KINOME)[cols]
    if (table.shape != (528, 2) or list(table.columns) != cols
            or table.isna().any().any() or not table['UniprotID'].is_unique
            or not table.equals(original_table)):
        raise ValueError('Minimal kinome does not preserve the original ordered mappings')
    if sha_bytes(table.to_csv(index=False, lineterminator='\n').encode('utf-8')) != KINOME_CANONICAL:
        raise ValueError('Minimal kinome canonical SHA-256 mismatch')
    print('PASS: minimal kinome, 528 ordered mappings, exact XLSX and canonical SHA256')
    release = {rel: dict(record) for rel, record in records.items()}
    for rel, fp, transform in [(DRUG, drug, 'Remove KiRHub rows; validated 937-record CSV'),
                               (CURATED, {'bytes':len(curated),'sha256':sha_bytes(curated)}, 'Normalize terminal LF to a single newline'),
                               (KINOME, kinome, 'Retain only UniprotID and Gene Names in original order; both CLI loaders validated')]:
        release[rel].update(fp, production_sha256=records[rel]['sha256'], transformation=transform)
    manifest = {'schema_version':1, 'snapshot_audit_date':'2026-12-05',
                'production_manifest_sha256':fingerprint(args.production_manifest)['sha256'],
                'files':[release[p] for p in sorted(release)]}
    payload = (json.dumps(manifest, indent=2, ensure_ascii=False)+'\n').encode('utf-8')
    m = args.manifest
    if m.exists() and m.read_bytes() != payload:
        raise ValueError(f'Release manifest already exists with different contents: {m}')
    # Preflight existing files before writing any new ones.
    for rel, record in sorted(release.items()):
        dst = safe_destination(private, rel)
        if dst.exists():
            check(dst, record)
    for rel, record in sorted(release.items()):
        dst = safe_destination(private, rel)
        status = publish_file(dst, record, src=kinome_candidate if rel == KINOME else production/rel,
                              data=curated if rel == CURATED else None)
        print(f'{status}: {rel}')
    publish_file(m, {'bytes':len(payload),'sha256':sha_bytes(payload)}, data=payload)
    print(f'PASS: private snapshot verified, 20/20 files; release manifest: {m}')


def selected(args):
    paths = set(CORE)
    if args.mode != 'activity':
        paths |= PHOS
        paths |= {COHORTS[args.cancer]} if args.cancer else set(COHORTS.values())
    elif args.cancer:
        raise ValueError('--cancer is only valid for phosphorylation mode')
    if args.examples:
        paths |= set(EXAMPLES.values()) if args.mode == 'all' else {EXAMPLES[args.mode]}
    return paths


def run(args):
    records = read_manifest(args.manifest)
    if (records[DRUG]['sha256'] != DRUG_RELEASE or records[CURATED]['sha256'] != KSR_RELEASE
            or records[KINOME]['sha256'] != KINOME_RELEASE):
        raise ValueError('Use the updated release manifest with the validated minimal kinome')
    paths = selected(args)
    target = args.target.resolve()
    if args.command == 'install':
        source = args.source.resolve()
        if source == target or source.is_relative_to(target) or target.is_relative_to(source):
            raise ValueError('Source and target directories must be separate')
        for rel in sorted(paths):
            dst = safe_destination(target, rel)
            if rel == OMNIPATH and dst.exists():
                check(dst, records[rel], allow_reconstructed=True)
                continue  # separately fetched and validated OmniPath
            check(source / rel, records[rel], allow_reconstructed=True)
            if dst.exists():
                check(dst, records[rel], allow_reconstructed=True)
        for rel in sorted(paths):
            dst = safe_destination(target, rel)
            print(f'{publish_file(dst, records[rel], src=source/rel, allow_reconstructed=True)}: {rel}')
    for rel in sorted(paths):
        check(safe_destination(target, rel), records[rel], allow_reconstructed=True)
        print(f'PASS: {rel}')
    # R preprocessing loads every CSV in each chosen cancer directory.
    for c, rel in COHORTS.items():
        if rel in paths:
            actual = {p.name for p in (target/rel).parent.glob('*.csv')}
            if actual != {Path(rel).name}:
                raise ValueError(f'Unexpected CSV files in {c} reference directory: {actual}')
    print(f'PASS: {len(paths)}/{len(paths)} selected reference files verified')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('prepare', help='Maintainer only: assemble the audited private release snapshot')
    p.add_argument('--production', type=Path, required=True)
    p.add_argument('--private', type=Path, required=True)
    p.add_argument('--kinome-candidate', type=Path, required=True,
                   help='Exact validated two-column kinome XLSX (17,102 bytes)')
    p.add_argument('--production-manifest', type=Path, default=PRODUCTION_MANIFEST)
    p.add_argument('--manifest', type=Path, default=RELEASE_MANIFEST)
    for name in ('install','verify'):
        p = commands.add_parser(name, help=f'{name.capitalize()} locally obtained licensed reference files')
        if name == 'install':
            p.add_argument('--source', type=Path, required=True)
        p.add_argument('--target', type=Path, default=ROOT)
        p.add_argument('--manifest', type=Path, default=RELEASE_MANIFEST)
        p.add_argument('--mode', choices=['activity','phosphorylation','all'], required=True)
        p.add_argument('--cancer', choices=CANCERS)
        p.add_argument('--examples', action='store_true')
    args = parser.parse_args()
    if args.command == 'prepare':
        prepare(args)
    else:
        if args.mode == 'all' and args.cancer:
            parser.error('--mode all cannot be combined with --cancer')
        run(args)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        sys.exit(1)
