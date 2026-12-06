#!/usr/bin/env python3
"""Acquire four pinned KLAIC reference files into a licensed reference snapshot.

Only use this route after confirming the applicable third-party data permissions.
No pickle deserialization, no overwrite, no scientific calculations.
"""
import argparse
from pathlib import Path
import subprocess
import sys
from urllib.request import Request, urlopen

from install_reference_data import (
    RELEASE_MANIFEST, read_manifest, safe_destination, check,
    publish_file, sha_bytes,
)

COMMIT = 'd3dc977a2b31392f05973277e2c46662ac5449ce'
UPSTREAM = 'KLAIC/src/klaic/data/'
BASE = f'https://raw.githubusercontent.com/ZhangMenghuan-Tongji/KLAIC/{COMMIT}/{UPSTREAM}'
PINS = {
    'curated_lib.csv': (600365, '153d15ff6e9eb506cde50b3034b3909ee4cd01746bc4b246dbaa8ca5113cccb7'),
    'string700.pkl': (332762, 'c7b1cbf0817482e5232eac50387768e4859c633866cf1b440f9b7347a248383b'),
    'kl_kinase_gname2uid.pkl': (6389, '6f8a90e7bd0434e76a05e91d0d5b08f08151fd7e2ad5f55500657c9aa62ef7a0'),
    'uniprot_human_protein_fasta.pkl': (25172636, '8d3f0027e9808820c93462290d65f353d7d2a9188678b5ab8f2a2162f860de7c'),
}


def retrieve(name, size, repo):
    if repo is not None:
        return subprocess.check_output(
            ['git', '-C', str(repo), 'show', f'{COMMIT}:{UPSTREAM}{name}'],
            timeout=180,
        )
    request = Request(BASE + name, headers={'User-Agent': 'KinaRank-reference-installer/1'})
    with urlopen(request, timeout=120) as response:
        return response.read(size + 1)


def run(args):
    if not args.confirm_authorized:
        raise ValueError('Review docs/THIRD_PARTY_NOTICES.md and obtain applicable data permissions first; then use --confirm-authorized.')
    if args.git_repo is not None:
        if not args.git_repo.is_dir():
            raise ValueError('Git repository directory does not exist')
        subprocess.check_call(['git', '-C', str(args.git_repo), 'cat-file', '-e', COMMIT + '^{commit}'])
    records = read_manifest(args.manifest)
    root = args.target.resolve()
    pending = []
    # Check all pinned metadata and existing destination files first.
    for name, (size, digest) in PINS.items():
        rel = 'engine/klaic/data/' + name
        record = records[rel]
        if (record['bytes'], record['sha256']) != (size, digest):
            raise ValueError(f'Release manifest disagrees with fixed KLAIC pin: {rel}')
        dst = safe_destination(root, rel)
        if dst.exists():
            check(dst, record)
            print(f'EXISTS: {rel}', flush=True)
        else:
            pending.append((name, rel, record))
    # Fetch and validate all missing files before writing any of them.
    validated = []
    for name, rel, record in pending:
        data = retrieve(name, record['bytes'], args.git_repo)
        if len(data) != record['bytes'] or sha_bytes(data) != record['sha256']:
            raise ValueError(f'Unexpected upstream content: {name}; no unverified file installed')
        validated.append((rel, record, data))
        print(f'PASS: upstream SHA256 {name}', flush=True)
    for rel, record, data in validated:
        dst = safe_destination(root, rel)
        print(f'{publish_file(dst, record, data=data)}: {rel}', flush=True)
    for name in PINS:
        rel = 'engine/klaic/data/' + name
        check(safe_destination(root, rel), records[rel])
    print(f'PASS: 4/4 KLAIC reference files verified; commit {COMMIT}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--target', type=Path, required=True, help='Authorized reference snapshot directory, separate from the CLI installation')
    p.add_argument('--manifest', type=Path, default=RELEASE_MANIFEST)
    p.add_argument('--git-repo', type=Path, help='Read blobs from an existing KLAIC Git repository at the pinned commit; otherwise use the pinned raw URLs')
    p.add_argument('--confirm-authorized', action='store_true', help='Confirm that applicable source permissions for obtaining and using the data have been reviewed and obtained')
    args = p.parse_args()
    try:
        run(args)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
