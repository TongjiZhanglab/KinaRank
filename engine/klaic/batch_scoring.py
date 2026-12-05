"""Exact official KL Substrate scores with official batched percentile lookup.

The original KLAIC Substrate.percentile implementation compares an entire
background matrix once per site. Its official PhosphoProteomics.percentile
interface performs the same <= background count using sorted-score lookup.
Raw scores still come from Substrate.score (not the batch score method, whose
intermediate rounding differs). Reference matrices and final activity are never
substituted for fresh inferred results.
"""
from functools import lru_cache
from contextlib import contextmanager

import numpy as np
import pandas as pd
from tqdm.auto import tqdm
import kinase_library as kl

from . import functions, pipeline


@contextmanager
def _static_reference_cache():
    """Memoize official read-only resource getters; restore them after inference."""
    from kinase_library.modules import data
    originals = {}
    def memoize(function):
        cache = {}
        def cached(*args, **kwargs):
            key = (repr(args), repr(sorted(kwargs.items())))
            if key not in cache:
                cache[key] = function(*args, **kwargs)
            return cache[key]
        return cached
    try:
        for name in ['get_kinase_list', 'get_kinome_info', 'get_kinase_info', 'get_kinase_type',
                     'get_multiple_matrices', 'get_st_fav']:
            originals[name] = getattr(data, name)
            setattr(data, name, memoize(originals[name]))
        yield
    finally:
        for name, function in originals.items():
            setattr(data, name, function)


@lru_cache(maxsize=50000)
def _score(peptide):
    return kl.Substrate(peptide).score(sort_by='input')


def run_klaic(*args, **kwargs):
    with _static_reference_cache():
        return _run_klaic(*args, **kwargs)


def _run_klaic(expr, library='KL90', context_filter='string700', minsize=5):
    mat = pipeline.load_expr(expr)
    fasta = pipeline._read_pickle_resource('uniprot_human_protein_fasta.pkl')
    identifiers = pipeline._read_pickle_resource('kl_kinase_gname2uid.pkl')
    groups = {'ser_thr': [], 'tyrosine': []}
    errors = []
    for uid, pos, site in tqdm(pipeline._make_site_df(mat)[['UID', 'Pos', 'idx']].itertuples(index=False, name=None),
                               total=len(mat), desc='Fresh official KL scores'):
        if uid not in fasta or not isinstance(fasta[uid], str):
            continue  # Same missing-sequence rule as process_one_site.
        try:
            peptide = functions.extract_flank_for_kl(fasta[uid], int(pos), flank=7)
            score = _score(peptide)
            kind = 'tyrosine' if peptide[7].lower() == 'y' else 'ser_thr'
            groups[kind].append((site, peptide, score))
        except Exception as error:
            errors.append({'idx': site, 'uid': uid, 'pos': pos, 'error': repr(error)})
    frames, verification = [], []
    for kind, records in groups.items():
        if not records:
            continue
        peptides = [row[1] for row in records]
        scores = pd.DataFrame([row[2] for row in records], index=peptides)
        pps = kl.PhosphoProteomics(pd.DataFrame({'Sequence': peptides}), seq_col='Sequence', suppress_warnings=True)
        if len(pps.data) != len(records):
            raise ValueError('Official KL batch validation dropped a Substrate-validated sequence')
        values = pps.percentile(kin_type=kind, kinases=list(scores.columns), subs_scores=scores,
                                subs_scores_format='log2', values_only=True,
                                customized_scored_phosprot=kl._global_vars.all_scored_phosprot)
        # Audit representative sites against the original one-by-one method.
        indices = np.unique(np.linspace(0, len(records)-1, min(20, len(records)), dtype=int))
        for i in indices:
            expected = kl.Substrate(peptides[i]).percentile(sort_by='input').reindex(values.columns)
            if not np.array_equal(values.iloc[i].to_numpy(), expected.to_numpy()):
                raise ValueError('Official batch and per-site KL percentiles differ')
        verification.append({'kind': kind, 'sites': len(records), 'independent_site_checks': len(indices), 'max_error': 0.0})
        values.index = [r[0] for r in records]
        edges = values.where(values > 90).stack().rename('mor').reset_index()
        edges.columns = ['target', 'source', 'mor']
        edges['source'] = edges['source'].map(identifiers)
        edges['mor'] /= 100
        edges['SOURCE'] = 'KinaseLibrary'
        frames.append(edges)
    predicted = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=['target','source','mor','SOURCE'])
    ksr = pipeline.generate_ksr_library(mat, predicted, library=library)
    ksr = pipeline.apply_context_filter(ksr, context_filter=context_filter)
    activity = pipeline.infer_activity(mat, ksr, minsize=minsize)
    return pipeline.KLAICResult(activity=activity, ksr_library=ksr, kl_ksr=predicted,
                                kl_errors=pd.DataFrame(errors), batch_verification=verification)
