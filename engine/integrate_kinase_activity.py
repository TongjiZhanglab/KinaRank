#!/usr/bin/env python3
"""把处理后的磷酸化矩阵整合成激酶活性。

默认是两层：活性指示位点 + KLAIC。KLAIC 使用 KL90 和 string700，
在 conda 环境 test_klear 里重新推理。有活性指示位点定量的激酶用活性位点，
其余激酶用 KLAIC。

另一套是三层：活性指示位点、curated substrate 不少于 5 个时的 z-score，
以及 curated substrate 少于 5 个时已经算好的 KinaSpire。用 --method kinaspire 切换。

两套整合前都先在队列内按激酶做 row z-score。
"""

from __future__ import annotations

import argparse
import pickle
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.feather as feather

PROJECT_ROOT = Path(__file__).resolve().parents[1]
KINASE_NET_ROOT = Path("/home/KinaseNetwork_Project")

PHOS_PATH = PROJECT_ROOT / "1.data/CPTAC/tumor_case_phos_imputed_list.pkl"
KINASPIRE_PATH = PROJECT_ROOT / "1.data/CPTAC/tumor_case_kin_act_kinaspire_list.pkl"
REFERENCE_PATH = PROJECT_ROOT / "1.data/CPTAC/tumor_case_integrated_kin_act_list.pkl"
ASITE_REFERENCE_PATH = PROJECT_ROOT / "1.data/CPTAC/tumor_case_kin_act_asite_list.pkl"
ZSCORE_REFERENCE_PATH = PROJECT_ROOT / "1.data/CPTAC/tumor_case_kin_act_zscore_list.pkl"
SOURCE_REFERENCE_PATH = PROJECT_ROOT / "1.data/CPTAC/tumor_case_activity_source_list.pkl"

KLAIC_COHORTS = ["BIC", "CA", "LA", "LSCC", "OSC"]
KLAIC_LIBRARY = "KL90"
KLAIC_CONTEXT = "string700"
KLAIC_MINSIZE = 5
KLAIC_WORKERS = 32
KLAIC_PYTHON = Path("/opt/conda/envs/test_klear/bin/python")
KLAIC_REFERENCE_PATH = (
    PROJECT_ROOT / "CPTAC_KLAIC/results/CPTAC_imputed/integrated_kin_act_list.pkl"
)
KLAIC_SOURCE_REFERENCE_PATH = (
    PROJECT_ROOT / "CPTAC_KLAIC/results/CPTAC_imputed/activity_source_list.pkl"
)
KLAIC_ASITE_REFERENCE_PATH = (
    PROJECT_ROOT / "CPTAC_KLAIC/results/CPTAC_imputed/kin_act_asite_list.pkl"
)
KLAIC_ACTIVITY_DIR = PROJECT_ROOT / "CPTAC_KLAIC/results/CPTAC_imputed"

KINOME_PATH = PROJECT_ROOT / "1.data/human_kinome/final_human_protein_kinase_with_anno.xlsx"
ACT_SITE_PATH = PROJECT_ROOT / "1.data/human_kinome/activity_indicating_sites.csv"
CURATED_FEATHER = (
    KINASE_NET_ROOT / "data/KSR/PhosphoSitePlus_KinasePhos_Kinase_Substrate.feather"
)
PRIOR_DIR = KINASE_NET_ROOT / "data/preprocessed_data_human_kinase"

COHORT_LIST = [
    "BIC",
    "CA",
    "CCRCC",
    "GBM",
    "HC",
    "HNSCC",
    "LA",
    "LSCC",
    "OSC",
    "PDA",
    "UCEC",
]
MIN_RICH_SUBSTRATES = 5
COMPARE_ATOL = 1e-8
COMPARE_RTOL = 1e-6


def leave_one_out_deviation(mat: pd.DataFrame) -> pd.DataFrame:
    """每个病例减去同队列其余病例的位点中位数。

    无缺失时与 DataFrame.median 逐列 leave-one-out 的结果一致，排序后按秩取中位数。
    """
    values = mat.to_numpy(dtype=float)
    if values.size == 0 or values.shape[1] < 2:
        return pd.DataFrame(np.nan, index=mat.index, columns=mat.columns)
    if np.isnan(values).any():
        out = np.empty_like(values)
        for i, case in enumerate(mat.columns):
            bg = mat.drop(columns=case)
            out[:, i] = mat[case].to_numpy(dtype=float) - bg.median(axis=1).to_numpy(dtype=float)
        return pd.DataFrame(out, index=mat.index, columns=mat.columns)

    n_sites, n = values.shape
    order = np.argsort(values, axis=1, kind="mergesort")
    sorted_vals = np.take_along_axis(values, order, axis=1)
    rank = np.empty_like(order)
    rank[np.arange(n_sites)[:, None], order] = np.arange(n)[None, :]
    n_bg = n - 1

    def pick(k: int) -> np.ndarray:
        idx = np.where(rank <= k, k + 1, k)
        return np.take_along_axis(sorted_vals, idx, axis=1)

    if n_bg % 2 == 1:
        median = pick(n_bg // 2)
    else:
        median = 0.5 * (pick(n_bg // 2 - 1) + pick(n_bg // 2))
    return pd.DataFrame(values - median, index=mat.index, columns=mat.columns)


def split_cols(df: pd.DataFrame) -> pd.DataFrame:
    """把用分号写在一起的激酶列拆成多列，数值沿用原列。"""
    for col in list(df.columns):
        if ";" in str(col):
            for new_col in str(col).split(";"):
                df[new_col] = df[col].to_list()
    return df.loc[:, ~df.columns.astype(str).str.contains(";")]


def run_zscore(
    mat: pd.DataFrame,
    network: pd.DataFrame,
    minsize: int = MIN_RICH_SUBSTRATES,
) -> pd.DataFrame:
    """底物 z-score。每个病例只保留当前有定量的靶点，并去掉靶点少于 minsize 的激酶。

    score = (W @ V) / (sd(V) * sqrt(|W| @ 1))
    """
    scores_rows = []
    for cond in mat.columns:
        observed = mat[cond].dropna()
        if observed.empty:
            continue

        edges = network[network["target"].isin(observed.index)].copy()
        if edges.empty:
            continue
        edges["_n"] = edges.groupby("source")["target"].transform("size")
        edges = edges[edges["_n"] >= minsize]
        if edges.empty:
            continue

        weights = edges.pivot_table(
            index="source",
            columns="target",
            values="mor",
            aggfunc="first",
            fill_value=0.0,
        )
        targets = weights.columns.intersection(observed.index)
        if len(targets) == 0:
            continue
        weight_arr = weights.loc[:, targets].to_numpy(dtype=float)
        observed_arr = observed.loc[targets].to_numpy(dtype=float).reshape(-1, 1)
        scale = float(np.std(observed_arr, ddof=1))
        if np.isnan(scale) or scale == 0.0:
            continue

        numerator = weight_arr @ observed_arr
        denominator = scale * np.sqrt(np.abs(weight_arr) @ np.ones((weight_arr.shape[1], 1)))
        scored = pd.DataFrame(
            {
                "source": weights.index,
                "condition": cond,
                "score": (numerator / denominator).ravel(),
            }
        )
        scored = scored[np.isfinite(scored["score"])]
        if not scored.empty:
            scores_rows.append(scored)

    if not scores_rows:
        return pd.DataFrame()

    scores = pd.concat(scores_rows, ignore_index=True)
    activity = scores.pivot_table(
        index="source", columns="condition", values="score", aggfunc="first"
    )
    activity.index.name = None
    activity.columns.name = None
    return activity


def row_zscore(df: pd.DataFrame) -> pd.DataFrame:
    """队列内按激酶标准化。标准差为 0 的行保持缺失。"""
    std = df.std(axis=1, ddof=1).replace(0, np.nan)
    return df.sub(df.mean(axis=1), axis=0).div(std, axis=0)


def load_pickle(path: Path):
    with path.open("rb") as handle:
        return pickle.load(handle)


def load_kinome(path: Path) -> pd.Series:
    kinome = pd.read_excel(path)
    kinases = kinome["UniprotID"].drop_duplicates()
    if kinases.empty:
        raise ValueError(f"激酶组为空: {path}")
    return kinases.reset_index(drop=True)


def load_activity_sites(path: Path, kinases: pd.Series) -> pd.DataFrame:
    sites = pd.read_csv(path)
    sites["phos_site"] = sites["phos_site"].str.replace(":", "_", regex=False)
    sites = sites[sites["ACC_ID"].isin(kinases)].copy()
    sites.index = sites["phos_site"]
    return sites


def load_curated_substrates(path: Path, kinases: pd.Series) -> pd.DataFrame:
    """PhosphoSitePlus curated 激酶-底物边。mor 使用表中的 SCORE。"""
    table = feather.read_table(
        path,
        columns=["KIN_ACC_ID", "SUB_ACC_ID", "SUB_MOD_RSD", "SOURCE", "SCORE"],
    )
    table = table.filter(pc.equal(table["SOURCE"], "PhosphoSitePlus"))
    curated = table.to_pandas()
    curated = curated[curated["KIN_ACC_ID"].isin(set(kinases))].copy()
    curated = pd.DataFrame(
        {
            "source": curated["KIN_ACC_ID"].to_numpy(),
            "target": (curated["SUB_ACC_ID"] + ":" + curated["SUB_MOD_RSD"]).to_numpy(),
            "mor": curated["SCORE"].to_numpy(dtype=float),
        }
    )
    return curated.drop_duplicates()


def curated_substrate_counts(curated: pd.DataFrame, sites: pd.Index) -> pd.Series:
    """统计在当前矩阵中鉴定到的 curated substrate 数。"""
    detected = curated.loc[curated["target"].isin(set(sites)), ["source", "target"]]
    detected = detected.drop_duplicates()
    if detected.empty:
        return pd.Series(dtype=int)
    return detected.groupby("source")["target"].nunique()


def sparse_kinases(counts: pd.Series, kinases: pd.Series) -> list[str]:
    """鉴定到的 curated substrate 少于 5 个的激酶，包括一个都没有的激酶。"""
    aligned = counts.reindex(kinases, fill_value=0)
    return aligned[aligned < MIN_RICH_SUBSTRATES].index.tolist()


def cohort_curated_network(cohort: str, curated: pd.DataFrame) -> pd.DataFrame:
    """z-score 使用的边：先验网络中 mor > 0、且与 curated substrate 的 source/target/mor 一致。"""
    prior = pd.read_parquet(PRIOR_DIR / cohort / "prior.parquet")
    prior = split_cols(prior.T).T
    edges = prior.stack().rename("mor").reset_index()
    edges.columns = ["source", "target", "mor"]
    edges = edges[edges["mor"] > 0]
    return edges.merge(curated, on=["source", "target", "mor"])


def activity_from_sites(
    phos: pd.DataFrame,
    act_site: pd.DataFrame,
    kinases: pd.Series,
) -> pd.DataFrame:
    """活性指示位点：位点偏移按归一化权重汇总到激酶。"""
    cases = pd.Index(sorted(phos.columns))
    sites = act_site[act_site["phos_site"].isin(phos.index)].copy()
    sites = sites[sites["ACC_ID"].isin(kinases)]
    if sites.empty:
        return pd.DataFrame(index=pd.Index([], name=None), columns=cases, dtype=float)

    weights = sites.pivot(index="phos_site", columns="ACC_ID", values="weight").fillna(0.0)
    weights = weights.div(weights.abs().sum(axis=0), axis=1)
    deviation = leave_one_out_deviation(phos.loc[weights.index, cases])
    # 行是病例、列是激酶；再转回激酶 × 病例
    scored = deviation.T.to_numpy(dtype=float) @ weights.to_numpy(dtype=float)
    activity = pd.DataFrame(scored, index=cases, columns=weights.columns).T
    activity = activity.reindex(kinases)
    return activity.loc[~activity.isna().all(axis=1)]


def activity_from_sites_observed(
    phos: pd.DataFrame,
    act_site: pd.DataFrame,
    kinases: pd.Series,
) -> pd.DataFrame:
    """活性指示位点。只在当前病例有定量的位点上重新归一化权重。"""
    cases = pd.Index(sorted(phos.columns))
    sites = act_site[act_site["phos_site"].isin(phos.index)].copy()
    sites = sites[sites["ACC_ID"].isin(kinases)]
    if sites.empty:
        return pd.DataFrame(index=pd.Index([], name="ACC_ID"), columns=cases, dtype=float)

    weights = sites.pivot(index="phos_site", columns="ACC_ID", values="weight").fillna(0.0)
    weights = weights.div(weights.abs().sum(axis=0), axis=1)
    deviation = leave_one_out_deviation(phos.loc[weights.index, cases])
    logfc = deviation.to_numpy(dtype=float)
    valid = np.isfinite(logfc).astype(float)
    weight_arr = weights.to_numpy(dtype=float)
    numerator = np.nan_to_num(logfc, nan=0.0).T @ weight_arr
    denominator = valid.T @ np.abs(weight_arr)
    denominator = np.where(denominator == 0, np.nan, denominator)
    scored = numerator / denominator
    return pd.DataFrame(scored, index=cases, columns=weights.columns).T


def integrate_asite_over_substrate(
    asite: pd.DataFrame,
    substrate: pd.DataFrame,
    kinases: pd.Series,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """活性指示位点优先，其余位置使用底物层活性。"""
    asite = row_zscore(asite.reindex(kinases))
    substrate = row_zscore(substrate.reindex(kinases))
    cases = asite.columns.intersection(substrate.columns)
    asite = asite.loc[:, cases]
    substrate = substrate.loc[:, cases]

    source = pd.DataFrame("substrate", index=kinases, columns=cases)
    integrated = substrate.copy()
    observed = asite.notna()
    integrated = asite.combine_first(integrated)
    source[observed] = "asite"
    return integrated, source


def write_klaic_expr(phos: pd.DataFrame, path: Path) -> None:
    """写成 KLAIC 读取的位点偏移表。行名用下划线，例如 O60343_S318。"""
    deviation = leave_one_out_deviation(phos)
    deviation.index = deviation.index.astype(str).str.replace(":", "_", regex=False)
    deviation.index.name = None
    deviation.to_csv(path, sep="\t")


def run_klaic_activity(
    expr_path: Path,
    workers: int,
    library: str,
    context_filter: str,
    minsize: int,
    python_path: Path,
) -> pd.DataFrame:
    """在 test_klear 中运行 KLAIC，返回激酶活性矩阵。"""
    try:
        from engine import klaic
    except ImportError:
        klaic = None

    if klaic is not None:
        result = klaic.run_klaic(
            expr_path,
            library=library,
            context_filter=context_filter,
            n_workers=workers,
            minsize=minsize,
        )
        return result.activity

    if not python_path.exists():
        raise FileNotFoundError(f"找不到 test_klear 解释器: {python_path}")

    with tempfile.TemporaryDirectory(prefix="klaic_activity_") as tmp:
        out_path = Path(tmp) / "activity.parquet"
        command = [
            str(python_path),
            "-u",
            str(Path(__file__).resolve()),
            "--klaic-worker",
            "--expr",
            str(expr_path),
            "--activity-out",
            str(out_path),
            "--library",
            library,
            "--context-filter",
            context_filter,
            "--workers",
            str(workers),
            "--minsize",
            str(minsize),
        ]
        subprocess.run(command, check=True)
        return pd.read_parquet(out_path)


def compute_klaic_layers(
    phos_list: dict,
    cohorts: list[str],
    workers: int,
    library: str,
    context_filter: str,
    minsize: int,
    python_path: Path,
):
    kinases = load_kinome(KINOME_PATH)
    act_site = load_activity_sites(ACT_SITE_PATH, kinases)
    print(f"激酶 {len(kinases)} 个, 活性位点 {act_site['phos_site'].nunique()} 个")

    asite_list = {}
    klaic_list = {}
    integrated_list = {}
    source_list = {}

    with tempfile.TemporaryDirectory(prefix="klaic_expr_") as tmp:
        expr_dir = Path(tmp)
        for cohort in cohorts:
            if cohort not in phos_list:
                raise KeyError(f"磷酸化矩阵缺少队列 {cohort}")
            phos = phos_list[cohort]
            print(
                f"\n{cohort}: 磷酸化矩阵 {phos.shape[0]} 位点 × {phos.shape[1]} 病例",
                flush=True,
            )
            asite_list[cohort] = activity_from_sites_observed(phos, act_site, kinases)
            print(f"  活性位点激酶 {asite_list[cohort].shape[0]}", flush=True)

            expr_path = expr_dir / f"{cohort}.txt"
            write_klaic_expr(phos, expr_path)
            print(
                f"  运行 KLAIC {library} / {context_filter} / minsize={minsize}",
                flush=True,
            )
            klaic_list[cohort] = run_klaic_activity(
                expr_path,
                workers=workers,
                library=library,
                context_filter=context_filter,
                minsize=minsize,
                python_path=python_path,
            )
            print(f"  KLAIC 活性 {klaic_list[cohort].shape}", flush=True)

            integrated, source = integrate_asite_over_substrate(
                asite_list[cohort],
                klaic_list[cohort],
                kinases,
            )
            integrated_list[cohort] = integrated
            source_list[cohort] = source
            print(f"  整合矩阵 {integrated.shape}", flush=True)

    return {
        "asite": asite_list,
        "klaic": klaic_list,
        "integrated": integrated_list,
        "source": source_list,
    }


def integrate_cohort(
    asite: pd.DataFrame,
    substrate: pd.DataFrame,
    kinaspire: pd.DataFrame,
    sparse_ids: list[str],
    kinases: pd.Series,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """按 asite > KinaSpire (sparse) > substrate z-score (rich) 整合。"""
    asite = row_zscore(asite.reindex(kinases))
    substrate = row_zscore(substrate.reindex(kinases))
    kinaspire = row_zscore(kinaspire.reindex(kinases))

    cases = asite.columns.intersection(substrate.columns).intersection(kinaspire.columns)
    asite = asite.loc[:, cases]
    substrate = substrate.loc[:, cases]
    kinaspire = kinaspire.loc[:, cases]

    source = pd.DataFrame("substrate", index=kinases, columns=cases)
    integrated = substrate.copy()

    sparse_mask = integrated.index.isin(sparse_ids)
    if sparse_mask.any():
        integrated.loc[sparse_mask] = kinaspire.loc[sparse_mask]
        source.loc[sparse_mask, :] = "kinaspire"

    asite_observed = asite.notna()
    integrated = asite.combine_first(integrated)
    source[asite_observed] = "asite"
    return integrated, source


def compare_maps(
    predicted: dict,
    reference: dict,
    label: str,
    numeric: bool,
) -> bool:
    """按队列对齐后比较。数值矩阵看最大绝对误差，注释矩阵看是否完全一致。"""
    print(f"\n[{label}]")
    ok = True
    cohorts = list(reference.keys())
    missing = [cohort for cohort in cohorts if cohort not in predicted]
    extra = [cohort for cohort in predicted if cohort not in cohorts]
    if missing or extra:
        ok = False
        print(f"  队列不一致 missing={missing} extra={extra}")

    for cohort in cohorts:
        if cohort not in predicted:
            continue
        pred = predicted[cohort]
        ref = reference[cohort]
        aligned = pred.reindex(index=ref.index, columns=ref.columns)
        index_same = pred.index.equals(ref.index)
        columns_same = pred.columns.equals(ref.columns)
        if numeric:
            mismatch = aligned.isna() ^ ref.isna()
            n_mismatch = int(mismatch.to_numpy().sum())
            delta = (aligned - ref).abs()
            max_abs = float(delta.stack().max()) if delta.notna().any().any() else 0.0
            close = n_mismatch == 0 and (max_abs <= COMPARE_ATOL or np.isclose(max_abs, 0.0))
            if n_mismatch == 0 and np.isfinite(max_abs):
                close = np.allclose(
                    aligned.to_numpy(dtype=float),
                    ref.to_numpy(dtype=float),
                    atol=COMPARE_ATOL,
                    rtol=COMPARE_RTOL,
                    equal_nan=True,
                )
            status = "OK" if close and index_same and columns_same else "DIFF"
            print(
                f"  {cohort:6s} {status} shape={tuple(ref.shape)} "
                f"index={index_same} columns={columns_same} "
                f"nan_mismatch={n_mismatch} max_abs={max_abs:.3e}"
            )
            if status != "OK":
                ok = False
                if n_mismatch:
                    positions = mismatch.stack()
                    print(f"    nan 不一致示例: {list(positions[positions].index[:3])}")
                if delta.notna().any().any():
                    largest = delta.stack().sort_values(ascending=False).head(3)
                    print(f"    最大差值: {largest.to_dict()}")
        else:
            same = aligned.astype(str).equals(ref.astype(str)) and index_same and columns_same
            n_diff = int((aligned.astype(str) != ref.astype(str)).to_numpy().sum())
            status = "OK" if same else "DIFF"
            print(
                f"  {cohort:6s} {status} shape={tuple(ref.shape)} "
                f"index={index_same} columns={columns_same} n_diff={n_diff}"
            )
            if not same:
                ok = False
    return ok


def compute_layers(phos_list: dict, kinaspire_list: dict, cohorts: list[str]):
    kinases = load_kinome(KINOME_PATH)
    act_site = load_activity_sites(ACT_SITE_PATH, kinases)
    curated = load_curated_substrates(CURATED_FEATHER, kinases)
    print(
        f"激酶 {len(kinases)} 个, 活性位点 {act_site['phos_site'].nunique()} 个, "
        f"curated 边 {len(curated)} 条"
    )

    asite_list = {}
    zscore_list = {}
    integrated_list = {}
    source_list = {}
    sparse_list = {}

    for cohort in cohorts:
        if cohort not in phos_list:
            raise KeyError(f"磷酸化矩阵缺少队列 {cohort}")
        if cohort not in kinaspire_list:
            raise KeyError(f"KinaSpire 结果缺少队列 {cohort}")

        phos = phos_list[cohort]
        print(f"\n{cohort}: 磷酸化矩阵 {phos.shape[0]} 位点 × {phos.shape[1]} 病例", flush=True)

        asite_list[cohort] = activity_from_sites(phos, act_site, kinases)
        print(f"  活性位点激酶 {asite_list[cohort].shape[0]}", flush=True)

        network = cohort_curated_network(cohort, curated)
        deviation = leave_one_out_deviation(phos)
        zscore_list[cohort] = run_zscore(deviation, network, minsize=MIN_RICH_SUBSTRATES)
        print(
            f"  curated 网络边 {len(network)}, z-score 激酶 {zscore_list[cohort].shape[0]}",
            flush=True,
        )

        counts = curated_substrate_counts(curated, phos.index)
        sparse_ids = sparse_kinases(counts, kinases)
        sparse_list[cohort] = sparse_ids
        n_rich = int(counts.reindex(kinases, fill_value=0).ge(MIN_RICH_SUBSTRATES).sum())
        print(
            f"  鉴定底物 ≥{MIN_RICH_SUBSTRATES} 的激酶 {n_rich}, "
            f"<{MIN_RICH_SUBSTRATES} 的激酶 {len(sparse_ids)}",
            flush=True,
        )

        integrated, source = integrate_cohort(
            asite_list[cohort],
            zscore_list[cohort],
            kinaspire_list[cohort],
            sparse_ids,
            kinases,
        )
        integrated_list[cohort] = integrated
        source_list[cohort] = source
        print(f"  整合矩阵 {integrated.shape}", flush=True)

    return {
        "asite": asite_list,
        "zscore": zscore_list,
        "integrated": integrated_list,
        "source": source_list,
        "sparse": sparse_list,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="计算并整合激酶活性，再与已有结果比较")
    parser.add_argument(
        "--method",
        choices=["klaic", "kinaspire"],
        default="klaic",
        help="klaic 是活性位点 + KLAIC；kinaspire 是活性位点 + curated z-score + KinaSpire",
    )
    parser.add_argument("--klaic-worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--expr", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--activity-out", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--library", default=KLAIC_LIBRARY)
    parser.add_argument("--context-filter", default=KLAIC_CONTEXT)
    parser.add_argument("--workers", type=int, default=KLAIC_WORKERS)
    parser.add_argument("--minsize", type=int, default=KLAIC_MINSIZE)
    parser.add_argument("--klaic-python", type=Path, default=KLAIC_PYTHON)
    parser.add_argument("--phos", type=Path, default=PHOS_PATH)
    parser.add_argument("--kinaspire", type=Path, default=KINASPIRE_PATH)
    parser.add_argument("--reference", type=Path, default=None)
    parser.add_argument("--asite-reference", type=Path, default=None)
    parser.add_argument("--zscore-reference", type=Path, default=None)
    parser.add_argument("--source-reference", type=Path, default=None)
    parser.add_argument(
        "--cohorts",
        nargs="*",
        default=None,
        help="要计算的队列。klaic 默认 BIC/CA/LA/LSCC/OSC，kinaspire 默认 11 个队列",
    )
    return parser.parse_args()


def run_klaic_worker(args: argparse.Namespace) -> int:
    from engine import klaic

    if args.expr is None or args.activity_out is None:
        raise ValueError("KLAIC worker 需要 --expr 和 --activity-out")
    result = klaic.run_klaic(
        args.expr,
        library=args.library,
        context_filter=args.context_filter,
        n_workers=args.workers,
        minsize=args.minsize,
    )
    if result.activity is None or result.activity.empty:
        raise RuntimeError(f"KLAIC 没有返回活性矩阵: {args.expr}")
    args.activity_out.parent.mkdir(parents=True, exist_ok=True)
    result.activity.to_parquet(args.activity_out)
    return 0


def reference_for(path: Path | None, cohorts: list[str]) -> dict | None:
    if path is None or not path.exists():
        return None
    loaded = load_pickle(path)
    missing = [cohort for cohort in cohorts if cohort not in loaded]
    if missing:
        raise KeyError(f"{path} 缺少队列 {missing}")
    return {cohort: loaded[cohort] for cohort in cohorts}


def saved_klaic_activity(cohorts: list[str], library: str, context_filter: str) -> dict | None:
    loaded = {}
    for cohort in cohorts:
        path = KLAIC_ACTIVITY_DIR / f"{cohort}_activity_{library.lower()}_{context_filter}.parquet"
        if not path.exists():
            return None
        loaded[cohort] = pd.read_parquet(path)
    return loaded


def main() -> int:
    args = parse_args()
    if args.klaic_worker:
        return run_klaic_worker(args)

    if args.cohorts is None:
        args.cohorts = KLAIC_COHORTS if args.method == "klaic" else COHORT_LIST
    cohorts = list(args.cohorts)
    phos_list = load_pickle(args.phos)

    if args.method == "klaic":
        layers = compute_klaic_layers(
            phos_list,
            cohorts,
            workers=args.workers,
            library=args.library,
            context_filter=args.context_filter,
            minsize=args.minsize,
            python_path=args.klaic_python,
        )
        reference_path = args.reference or KLAIC_REFERENCE_PATH
        asite_path = args.asite_reference or KLAIC_ASITE_REFERENCE_PATH
        source_path = args.source_reference or KLAIC_SOURCE_REFERENCE_PATH
        zscore_path = args.zscore_reference
    else:
        kinaspire_list = load_pickle(args.kinaspire)
        layers = compute_layers(phos_list, kinaspire_list, cohorts)
        reference_path = args.reference or REFERENCE_PATH
        asite_path = args.asite_reference or ASITE_REFERENCE_PATH
        source_path = args.source_reference or SOURCE_REFERENCE_PATH
        zscore_path = args.zscore_reference or ZSCORE_REFERENCE_PATH

    ok = True
    reference = reference_for(reference_path, cohorts)
    if reference is None:
        raise FileNotFoundError(f"找不到整合结果: {reference_path}")
    ok = compare_maps(layers["integrated"], reference, "整合活性", numeric=True) and ok

    asite_ref = reference_for(asite_path, cohorts)
    if asite_ref is not None:
        ok = compare_maps(layers["asite"], asite_ref, "活性位点", numeric=True) and ok
    source_ref = reference_for(source_path, cohorts)
    if source_ref is not None:
        ok = compare_maps(layers["source"], source_ref, "活性来源", numeric=False) and ok
    if args.method == "kinaspire":
        zscore_ref = reference_for(zscore_path, cohorts)
        if zscore_ref is not None:
            ok = compare_maps(layers["zscore"], zscore_ref, "substrate z-score", numeric=True) and ok
    else:
        klaic_ref = saved_klaic_activity(cohorts, args.library, args.context_filter)
        if klaic_ref is not None:
            ok = compare_maps(layers["klaic"], klaic_ref, "KLAIC 活性", numeric=True) and ok

    print("\n复现结果:", "一致" if ok else "不一致")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
