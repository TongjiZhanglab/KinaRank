#!/usr/bin/env python3
"""Pinned Linux R 4.5.3 dependency setup for KinaRank; standard-library only.

Maintainers: freeze-dreamai generates a patch and exact file manifests from
already validated sources. Users: prepare, install, verify. No sudo, system
package changes, or production paths are embedded in this script.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import urllib.error

ROOT = Path(__file__).resolve().parents[1]
ENV = ROOT / 'environment'
PATCH = ROOT / 'patches/dreamai-validated.patch'
DREAM_MANIFEST = ENV / 'dreamai-source-manifest.json'
REPO = 'https://github.com/WangLab-MSSM/DreamAI.git'
COMMIT = '7e395b3a662d0ad129abcccfacf4b86a87b618f0'
CHANGED = {'R/Brinn.R', 'R/DreamAI_bagging.R', 'R/main.R', 'R/RegImpute.R'}
EXCLUDED = {'.git', '.Rbuildignore', '.Rproj.user', '_Rhistory', 'NULL'}
SUFFIXES = {'.o', '.so', '.dll', '.Rproj', '.dylib', '.a'}


def require(condition, msg):
    if not condition:
        raise RuntimeError(msg)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest() if hasattr(hashlib, 'file_digest') else stream_hash(f)


def stream_hash(f):
    h = hashlib.sha256()
    for b in iter(lambda: f.read(1024 * 1024), b''):
        h.update(b)
    return h.hexdigest()


def run(args, **kw):
    return subprocess.run([str(x) for x in args], check=True, **kw)


def output(args, **kw):
    return run(args, stdout=subprocess.PIPE, text=True, **kw).stdout.strip()


def files(tree):
    require(tree.is_dir(), f'Missing source tree: {tree}')
    result = {}
    for p in sorted(tree.rglob('*')):
        rel = p.relative_to(tree)
        if any(part in EXCLUDED for part in rel.parts) or p.suffix in SUFFIXES:
            continue
        require(not p.is_symlink(), f'Unexpected source symlink: {rel}')
        if p.is_file():
            result[rel.as_posix()] = {'bytes': p.stat().st_size, 'sha256': sha(p)}
    require('DESCRIPTION' in result and 'R/main.R' in result, 'Not a DreamAI package source tree')
    return result


def copy_tree(source, dest):
    for rel in files(source):
        p = dest / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source / rel, p)


def compare(actual, expected, name):
    diff = sorted(k for k in set(actual) | set(expected) if actual.get(k) != expected.get(k))
    require(not diff, f'{name} mismatch: {diff[:20]}')


def check_checkout(tree):
    require(output(['git', '-C', tree, 'rev-parse', 'HEAD']) == COMMIT, 'Wrong DreamAI upstream commit')
    require(not output(['git', '-C', tree, 'status', '--porcelain', '--untracked-files=no']), 'Upstream checkout is modified')


def apply_patch(tree, patch):
    run(['git', 'apply', '--check', '--whitespace=nowarn', patch], cwd=tree)
    run(['git', 'apply', '--whitespace=nowarn', patch], cwd=tree)


def save_once(path, data):
    if path.exists():
        require(path.read_bytes() == data, f'Existing file differs: {path}')
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as f:
            f.write(data)


def freeze(upstream, validated):
    check_checkout(upstream)
    before, after = files(upstream), files(validated)
    require(set(before) == set(after), f'Unexpected added/deleted source files: {sorted(set(before)^set(after))}')
    changes = {k for k in before if before[k] != after[k]}
    require(changes == CHANGED, f'Unexpected changed files: {sorted(changes)}')
    diffs = []
    for rel in sorted(changes):
        p = subprocess.run(['diff', '-u', '--label', 'a/'+rel, '--label', 'b/'+rel,
                            str(upstream/rel), str(validated/rel)], stdout=subprocess.PIPE)
        require(p.returncode == 1 and p.stdout.startswith(b'--- '), f'Cannot generate patch: {rel}')
        diffs.append(p.stdout)
    patch = b''.join(diffs)
    with tempfile.TemporaryDirectory(prefix='kinarank-dreamai-freeze-') as d:
        tmp = Path(d)
        copy_tree(upstream, tmp/'source')
        (tmp/'patch').write_bytes(patch)
        apply_patch(tmp/'source', tmp/'patch')
        compare(files(tmp/'source'), after, 'Reconstructed DreamAI')
    manifest = {'upstream': REPO, 'commit': COMMIT, 'package': 'DreamAI', 'version': '0.1.0',
                'upstream_files': before, 'validated_files': after,
                'patch_sha256': digest(patch), 'excluded_names': sorted(EXCLUDED),
                'excluded_suffixes': sorted(SUFFIXES)}
    save_once(PATCH, patch)
    save_once(DREAM_MANIFEST, (json.dumps(manifest, indent=2, sort_keys=True)+'\n').encode())
    print(f'PASS: {len(after)} source files reconstructed, {len(changes)} patched R files')
    print('Saved:', PATCH.relative_to(ROOT), DREAM_MANIFEST.relative_to(ROOT))


def tsv(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def manifests():
    rows = tsv(ENV/'r-source-release-manifest.tsv')
    order = tsv(ENV/'r-install-order.tsv')
    versions = tsv(ENV/'r-package-versions.tsv')
    by_name = {r['package']:r for r in rows}
    expected = {r['Package']:r['Version'] for r in versions}
    require(len(rows) == len(by_name) == 76, 'Expected 76 unique source archives')
    require(len(order) == len(expected) == 77 and len({r['Package'] for r in order}) == 77, 'Expected 77 unique packages')
    require({r['Package']:r['Version'] for r in order} == expected, 'Install-order/version mismatch')
    require(expected.get('DreamAI') == '0.1.0' and set(by_name) == set(expected)-{'DreamAI'}, 'DreamAI/archive set mismatch')
    for name, r in by_name.items():
        require(re.fullmatch(r'[A-Za-z][A-Za-z0-9.]*', name) and re.fullmatch(r'[0-9][0-9.-]*', r['version']), 'Invalid package/version')
        require(r['version'] == expected[name] and r['filename'] == f"{name}_{r['version']}.tar.gz", f'Invalid archive name: {name}')
        require(r['source'].startswith('https://') and re.fullmatch('[0-9a-f]{64}', r['sha256']) and int(r['bytes'])>0, f'Invalid source entry: {name}')
    return by_name, order, expected


def check_archive(p, r):
    require(p.is_file() and p.stat().st_size == int(r['bytes']) and sha(p) == r['sha256'], f'Archive integrity mismatch: {p}')


def get_archive(cache, r, offline):
    p = cache/r['filename']
    if p.exists():
        check_archive(p, r)
        return
    require(not offline, f'Missing archive in offline mode: {p.name}')
    urls = [r['source']]
    # Fixed CRAN versions may move from contrib to Archive; the hash is unchanged.
    if r['source'] == 'https://cloud.r-project.org/src/contrib/'+p.name:
        urls.append('https://cloud.r-project.org/src/contrib/Archive/'+r['package']+'/'+p.name)
    for i, url in enumerate(urls):
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(dir=cache, prefix='.download-', delete=False) as f:
                tmp = Path(f.name)
                with urllib.request.urlopen(url, timeout=90) as response:
                    require(response.geturl().startswith('https://'), 'Non-HTTPS redirect')
                    remaining = int(r['bytes'])+1
                    while remaining:
                        b = response.read(min(1024*1024, remaining))
                        if not b:
                            break
                        f.write(b)
                        remaining -= len(b)
            check_archive(tmp, r)
            os.replace(tmp, p)
            return
        except urllib.error.HTTPError as e:
            if i+1 == len(urls) or e.code not in (404, 410):
                raise
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)


def source_for_install(cache, upstream, offline):
    m = json.loads(DREAM_MANIFEST.read_text())
    require(m['upstream'] == REPO and m['commit'] == COMMIT and m['version'] == '0.1.0', 'Wrong DreamAI provenance')
    require(sha(PATCH) == m['patch_sha256'], 'DreamAI patch hash mismatch')
    dest = cache/'DreamAI-patched'
    if dest.exists():
        compare(files(dest), m['validated_files'], 'Cached patched DreamAI')
        return dest
    with tempfile.TemporaryDirectory(dir=cache, prefix='.dreamai-') as d:
        tmp = Path(d)
        if upstream is None:
            require(not offline, 'Offline mode requires cached patched source or --upstream')
            checkout = tmp/'upstream'
            run(['git', 'init', '-q', checkout])
            run(['git', '-C', checkout, 'fetch', '--depth=1', REPO, COMMIT], timeout=300)
            run(['git', '-C', checkout, 'checkout', '--detach', 'FETCH_HEAD'])
            upstream = checkout/'Code'
        check_checkout(upstream)
        compare(files(upstream), m['upstream_files'], 'DreamAI upstream source')
        clean = tmp/'clean'
        copy_tree(upstream, clean)
        apply_patch(clean, PATCH)
        compare(files(clean), m['validated_files'], 'Patched DreamAI')
        clean.rename(dest)
    return dest


def prepare(cache, upstream, offline):
    archives, order, expected = manifests()
    cache.mkdir(parents=True, exist_ok=True)
    for i, (name, r) in enumerate(archives.items(), 1):
        get_archive(cache, r, offline)
        print(f'[{i}/76] PASS: {r["filename"]}', flush=True)
    source = source_for_install(cache, upstream, offline)
    print('PASS: 76/76 archives and patched DreamAI source verified', flush=True)
    return archives, order, expected, source


def r_environment(library, cache):
    site = cache/'empty-site-library'
    site.mkdir(parents=True, exist_ok=True)
    require(not any(site.iterdir()), 'Site library is not empty')
    env = os.environ.copy()
    env.update(R_LIBS='', R_LIBS_USER=str(library), R_LIBS_SITE=str(site),
               R_ENVIRON_USER='/dev/null', R_PROFILE_USER='/dev/null',
               R_ENVIRON='/dev/null', R_PROFILE='/dev/null', MAKEFLAGS='-j1',
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    env.pop('R_HOME', None)
    return env


def check_r(rscript, env):
    run([rscript, '--vanilla', '-e', 'stopifnot(getRversion()=="4.5.3"); cat(R.version.string,"\\n")'], env=env)


def verify(rscript, library, cache, expected):
    require(library.is_dir(), 'R library is missing')
    env = r_environment(library, cache)
    check_r(rscript, env)
    pairs = ','.join(f'"{k}"="{v}"' for k,v in sorted(expected.items()))
    code = f'''expected <- c({pairs})
lib <- Sys.getenv("R_LIBS_USER")
actual <- installed.packages(lib.loc=lib)
stopifnot(all(names(expected) %in% rownames(actual)))
stopifnot(all(actual[names(expected), "Version"] == expected))
for (p in names(expected)) {{
  stopifnot(normalizePath(find.package(p)) == normalizePath(file.path(lib,p)))
}}
cat("PASS: 77/77 R package versions and library paths\\n")
suppressPackageStartupMessages({{library(DreamAI); library(sva)}})
set.seed(42)
x <- matrix(rnorm(1000),100,10,dimnames=list(paste0("p",1:100),paste0("s",1:10)))
x[1,2] <- NA; x[3,5] <- NA
z <- as.matrix(DreamAI(x,k=10,method=c("KNN"),out="Ensemble")$Ensemble)
stopifnot(identical(dim(z),dim(x)), identical(dimnames(z),dimnames(x)), all(is.finite(z)))
stopifnot(isTRUE(all.equal(z[!is.na(x)],x[!is.na(x)],tolerance=1e-12)))
cat("PASS: DreamAI KNN\\n")
y <- sva::ComBat(dat=z,batch=rep(c("a","b"),each=5),par.prior=TRUE,prior.plots=FALSE)
stopifnot(identical(dim(y),dim(z)),all(is.finite(y)))
cat("PASS: ComBat\\n")
'''
    with tempfile.TemporaryDirectory(prefix='kinarank-r-check-') as d:
        run([rscript,'--vanilla','-e',code], env=env, cwd=d)


def install(args):
    library, cache, rscript = args.library.resolve(), args.cache.resolve(), args.rscript.resolve()
    require(rscript.is_file(), 'Provide the absolute path to R 4.5.3 Rscript')
    library.mkdir(parents=True, exist_ok=True)
    require(not any(library.iterdir()), 'Use a new empty R library; existing packages will not be overwritten')
    cache.mkdir(parents=True, exist_ok=True)
    env = r_environment(library,cache)
    check_r(rscript, env)
    archives, order, expected, dream = prepare(cache,args.upstream,args.offline)
    r = output([rscript,'--vanilla','-e','cat(file.path(R.home("bin"),"R"))'],env=env)
    with tempfile.TemporaryDirectory(prefix='kinarank-r-build-') as d:
        work = Path(d)
        # Install from a disposable copy so compilation cannot mutate the verified source cache.
        dream_copy = work/'DreamAI'
        copy_tree(dream,dream_copy)
        for i, rec in enumerate(order,1):
            name = rec['Package']
            source = dream_copy if name == 'DreamAI' else cache/archives[name]['filename']
            print(f'[{i}/77] Installing {name} {rec["Version"]}',flush=True)
            run([r,'CMD','INSTALL','--library='+str(library),source],env=env,cwd=work)
    verify(rscript,library,cache,expected)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command',required=True)
    f = sub.add_parser('freeze-dreamai',help='Maintainer only: create and test the exact source patch')
    f.add_argument('--upstream',type=Path,required=True)
    f.add_argument('--validated',type=Path,required=True)
    for cmd in ['prepare','install','verify']:
        a = sub.add_parser(cmd)
        a.add_argument('--cache',type=Path,required=True,help='Directory for verified source archives')
        if cmd != 'verify':
            a.add_argument('--upstream',type=Path,help='Optional unmodified upstream Code directory')
            a.add_argument('--offline',action='store_true')
        if cmd != 'prepare':
            a.add_argument('--rscript',type=Path,required=True)
            a.add_argument('--library',type=Path,required=True)
    args = p.parse_args()
    try:
        if args.command=='freeze-dreamai':
            freeze(args.upstream.resolve(),args.validated.resolve())
        elif args.command=='prepare':
            prepare(args.cache.resolve(),args.upstream,args.offline)
        elif args.command=='install':
            install(args)
        else:
            _,_,expected=manifests()
            verify(args.rscript.resolve(),args.library.resolve(),args.cache.resolve(),expected)
        return 0
    except (RuntimeError,OSError,ValueError,KeyError,subprocess.SubprocessError) as e:
        print('ERROR:',e,file=sys.stderr)
        return 1

if __name__=='__main__':
    sys.exit(main())
