"""从激酶活性矩阵计算病人网络指标，并做固定权重 rerank。

活性矩阵的行是 UniProt ID，列是病人。网络使用 OmniPath 中
激酶到激酶、consensus direction 且 stimulation 与 inhibition 互斥的边。
每个病人保留活性大于阈值的前若干个激酶；第 N 名若有完全相同的活性，并列激酶全部保留。
然后枚举 1–3 步通路，
再用 kinase_network_metrics.calculate_all_network_metrics 计算节点指标。
rerank 在每个病人的活跃激酶中把活跃度、方向性影响和可绕过性
按 3:6:1 合成排名。画图不在这个脚本里。
"""

from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from kinase_network_metrics import calculate_all_network_metrics

ACTIVITY_THRESHOLD = 1.282
TOP_N = 10
WEIGHT_A = 0.3
WEIGHT_D = 0.6
WEIGHT_B = 0.1

KINOME_PATH = PROJECT_ROOT / "1.data/human_kinome/final_human_protein_kinase_with_anno.xlsx"
INTERACTION_PATH = PROJECT_ROOT / "1.data/OmniPath/omnipath_interactions.parquet"
ACTIVITY_PICKLE = PROJECT_ROOT / "1.data/CPTAC/tumor_case_integrated_kin_act_list.pkl"
CASE_TABLE = PROJECT_ROOT / "1.data/CPTAC/case_tumor_df_5cancer.csv"
RESULT_DIR = PROJECT_ROOT / "3.results/kinase_network"

PATH_COLUMNS = [
    "Cohort",
    "Patient",
    "Source",
    "Target",
    "Path_ID",
    "Distance",
    "Path_type",
    "Bridge_1",
    "Bridge_1_active",
    "Bridge_2",
    "Bridge_2_active",
    "Path",
    "Edge_signs",
    "Path_sign",
    "Is_shortest",
    "Source_gene",
    "Target_gene",
    "Path_genes",
]

RANKING_COLUMNS = [
    "Cohort",
    "cell",
    "kinase",
    "activity",
    "iota",
    "sigma",
    "iota_norm",
    "sigma_norm",
    "directional_influence_score",
    "bypassability",
    "A",
    "D",
    "B",
    "score_A_only",
    "rank_A_only",
    "score_A_D",
    "rank_A_D",
    "score_A_D_B",
    "rank_A_D_B",
]


def load_gene_map(kinome_path: Path = KINOME_PATH) -> dict[str, str]:
    """UniProt ID 到首个 gene symbol。"""
    kinome = pd.read_excel(kinome_path)
    kinome["Gene_symbol"] = kinome["Gene Names"].str.split(" ").str[0]
    if kinome["UniprotID"].duplicated().any():
        raise ValueError("UniProt ID 在 kinome 表中不唯一。")
    if kinome["Gene_symbol"].duplicated().any():
        raise ValueError("Gene symbol 在 kinome 表中不唯一，无法作为网络节点名。")
    return kinome.set_index("UniprotID")["Gene_symbol"].to_dict()


def build_core_network(
    interactions: pd.DataFrame,
    id2gene: dict[str, str],
) -> pd.DataFrame:
    """保留有共识方向、且激活/抑制标记互斥的激酶-激酶边。"""
    kinase_ids = set(id2gene)
    net = interactions[
        interactions["source"].isin(kinase_ids) & interactions["target"].isin(kinase_ids)
    ].copy()
    core = net[
        (net["consensus_direction"] == True)  # noqa: E712
        & (net["consensus_stimulation"] ^ net["consensus_inhibition"])
    ].copy()
    core["sign"] = np.where(core["consensus_stimulation"], 1, -1)
    core["source_gene"] = core["source"].map(id2gene)
    core["target_gene"] = core["target"].map(id2gene)
    missing = core["source_gene"].isna() | core["target_gene"].isna()
    if missing.any():
        raise KeyError("核心网络中存在无法映射到 gene symbol 的 UniProt ID。")
    return core


def build_bridge_paths(core_net: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """预先展开 1、2、3 步简单通路。中间节点允许不是活跃激酶。"""
    edge = core_net[["source", "target", "sign"]].drop_duplicates().copy()
    path1 = edge.rename(columns={"source": "node_0", "target": "node_1", "sign": "sign_1"})
    path1["distance"] = 1

    path2 = path1.drop(columns="distance").merge(
        edge.rename(columns={"source": "node_1", "target": "node_2", "sign": "sign_2"}),
        on="node_1",
    )
    path2 = path2[
        (path2["node_0"] != path2["node_1"])
        & (path2["node_0"] != path2["node_2"])
        & (path2["node_1"] != path2["node_2"])
    ].copy()
    path2["distance"] = 2

    path3 = path2[["node_0", "node_1", "node_2", "sign_1", "sign_2"]].merge(
        edge.rename(columns={"source": "node_2", "target": "node_3", "sign": "sign_3"}),
        on="node_2",
    )
    path3 = path3[
        (path3["node_3"] != path3["node_0"])
        & (path3["node_3"] != path3["node_1"])
        & (path3["node_3"] != path3["node_2"])
    ].copy()
    path3["distance"] = 3
    return {"1-hop": path1, "2-hop": path2, "3-hop": path3}


def select_active_kinases(
    activity: pd.DataFrame,
    id2gene: dict[str, str],
    *,
    cohort: str,
    threshold: float = ACTIVITY_THRESHOLD,
    top_n: int = TOP_N,
) -> pd.DataFrame:
    """每个病人保留高于阈值的前 top_n 个激酶。

    按活性从高到低排序后，以第 top_n 个激酶的活性作为边界。活性严格高于边界的激酶全部保留，
    与边界完全相同的激酶也全部保留。因此边界上的并列会使候选多于 top_n。
    并列若只出现在边界以上、下一名活性更低，候选数仍是 top_n。
    """
    missing = [kinase for kinase in activity.index if kinase not in id2gene]
    if missing:
        raise KeyError(f"活性矩阵中有 {len(missing)} 个 UniProt 不在 kinome 对照表中，例如 {missing[:5]}")

    rows = []
    for patient in activity.columns:
        values = activity[patient].dropna()
        chosen = values[values > threshold].sort_values(ascending=False, kind="mergesort")
        if len(chosen) > top_n:
            boundary = chosen.iloc[top_n - 1]
            chosen = chosen[chosen >= boundary]
        for uniprot, score in chosen.items():
            rows.append(
                {
                    "Cohort": cohort,
                    "Patient": patient,
                    "UniprotID": uniprot,
                    "activity": float(score),
                    "kinase": id2gene[uniprot],
                }
            )
    columns = ["Cohort", "Patient", "UniprotID", "activity", "kinase"]
    return pd.DataFrame(rows, columns=columns)


def _patient_paths(patient: str, active, path1: pd.DataFrame, path2: pd.DataFrame, path3: pd.DataFrame) -> pd.DataFrame:
    """取出一个病人活跃激酶之间的 1–3 步通路。"""
    active = set(active)
    out = []

    p1 = path1[path1["node_0"].isin(active) & path1["node_1"].isin(active)].copy()
    if len(p1):
        out.append(
            pd.DataFrame(
                {
                    "Patient": patient,
                    "Source": p1["node_0"],
                    "Target": p1["node_1"],
                    "Distance": 1,
                    "Path_type": "Direct",
                    "Bridge_1": None,
                    "Bridge_2": None,
                    "Path": p1["node_0"] + ">" + p1["node_1"],
                    "Edge_signs": p1["sign_1"].astype(str),
                    "Path_sign": p1["sign_1"],
                }
            )
        )

    p2 = path2[path2["node_0"].isin(active) & path2["node_2"].isin(active)].copy()
    p2 = p2[
        (p2["node_0"] != p2["node_1"])
        & (p2["node_1"] != p2["node_2"])
        & (p2["node_0"] != p2["node_2"])
    ].copy()
    if len(p2):
        out.append(
            pd.DataFrame(
                {
                    "Patient": patient,
                    "Source": p2["node_0"],
                    "Target": p2["node_2"],
                    "Distance": 2,
                    "Path_type": "One_intermediate",
                    "Bridge_1": p2["node_1"],
                    "Bridge_1_active": p2["node_1"].isin(active),
                    "Bridge_2": None,
                    "Bridge_2_active": False,
                    "Path": p2["node_0"] + ">" + p2["node_1"] + ">" + p2["node_2"],
                    "Edge_signs": p2["sign_1"].astype(str) + ";" + p2["sign_2"].astype(str),
                    "Path_sign": p2["sign_1"] * p2["sign_2"],
                }
            )
        )

    p3 = path3[path3["node_0"].isin(active) & path3["node_3"].isin(active)].copy()
    p3 = p3[
        (p3["node_0"] != p3["node_1"])
        & (p3["node_0"] != p3["node_2"])
        & (p3["node_0"] != p3["node_3"])
        & (p3["node_1"] != p3["node_2"])
        & (p3["node_1"] != p3["node_3"])
        & (p3["node_2"] != p3["node_3"])
    ].copy()
    if len(p3):
        out.append(
            pd.DataFrame(
                {
                    "Patient": patient,
                    "Source": p3["node_0"],
                    "Target": p3["node_3"],
                    "Distance": 3,
                    "Path_type": "Two_intermediates",
                    "Bridge_1": p3["node_1"],
                    "Bridge_1_active": p3["node_1"].isin(active),
                    "Bridge_2": p3["node_2"],
                    "Bridge_2_active": p3["node_2"].isin(active),
                    "Path": p3["node_0"] + ">" + p3["node_1"] + ">" + p3["node_2"] + ">" + p3["node_3"],
                    "Edge_signs": (
                        p3["sign_1"].astype(str) + ";" + p3["sign_2"].astype(str) + ";" + p3["sign_3"].astype(str)
                    ),
                    "Path_sign": p3["sign_1"] * p3["sign_2"] * p3["sign_3"],
                }
            )
        )

    if not out:
        return pd.DataFrame()
    return pd.concat(out, ignore_index=True)


def build_patient_path_table(
    active_df: pd.DataFrame,
    bridge_paths: dict[str, pd.DataFrame],
    id2gene: dict[str, str],
) -> pd.DataFrame:
    """按 notebook 的规则整理全体病人的通路表。"""
    path1 = bridge_paths["1-hop"]
    path2 = bridge_paths["2-hop"]
    path3 = bridge_paths["3-hop"]
    frames = []
    for (cohort, patient), group in active_df.groupby(["Cohort", "Patient"], sort=False):
        patient_paths = _patient_paths(patient, group["UniprotID"].dropna(), path1, path2, path3)
        if len(patient_paths) == 0:
            continue
        patient_paths["Cohort"] = cohort
        frames.append(patient_paths)
    if not frames:
        return pd.DataFrame(columns=PATH_COLUMNS)

    path_level = pd.concat(frames, ignore_index=True)
    for column in ["Bridge_1", "Bridge_2", "Bridge_1_active", "Bridge_2_active"]:
        if column not in path_level.columns:
            path_level[column] = pd.NA

    min_distance = path_level.groupby(["Patient", "Source", "Target"])["Distance"].transform("min")
    path_level["Is_shortest"] = path_level["Distance"] == min_distance
    path_level["Path_ID"] = path_level.groupby(["Patient", "Source", "Target"]).cumcount() + 1
    path_level = path_level[
        [
            "Cohort",
            "Patient",
            "Source",
            "Target",
            "Path_ID",
            "Distance",
            "Path_type",
            "Bridge_1",
            "Bridge_1_active",
            "Bridge_2",
            "Bridge_2_active",
            "Path",
            "Edge_signs",
            "Path_sign",
            "Is_shortest",
        ]
    ].copy()
    path_level["Source_gene"] = path_level["Source"].map(id2gene)
    path_level["Target_gene"] = path_level["Target"].map(id2gene)
    path_level["Path_genes"] = path_level["Path"].map(
        lambda path: ">".join(id2gene[node] for node in path.split(">")) if path else None
    )
    if path_level[["Source_gene", "Target_gene", "Path_genes"]].isna().any().any():
        raise KeyError("通路中存在无法映射到 gene symbol 的 UniProt ID。")
    return path_level


def calculate_node_metrics(path_level: pd.DataFrame) -> pd.DataFrame:
    """计算通路两端活跃激酶的节点级网络指标。没有通路的病人不产生记录。"""
    if len(path_level) == 0:
        return pd.DataFrame()
    _pair_detail, node_df = calculate_all_network_metrics(
        path_level,
        path_col="Path_genes",
        source_col="Source_gene",
        target_col="Target_gene",
        path_sign_col="Path_sign",
        group_cols=("Cohort", "Patient"),
        lmax=3,
        normalization="maxabs",
        candidate_nodes="endpoints",
        bypass_sign_mode="all",
    )
    return node_df


def _percentile(values: pd.Series) -> pd.Series:
    """平均秩转为 0–1 百分位；只有一个有效候选时取 0.5。"""
    if len(values) <= 1:
        return pd.Series(0.5, index=values.index)
    return (values.rank(method="average") - 1) / (len(values) - 1)


def rerank_fixed_weights(
    active_df: pd.DataFrame,
    node_df: pd.DataFrame,
    *,
    weight_a: float = WEIGHT_A,
    weight_d: float = WEIGHT_D,
    weight_b: float = WEIGHT_B,
) -> pd.DataFrame:
    """把活跃激酶右连接到网络指标，并计算 A、A+D、A+D+B 排名。"""
    metric_cols = [
        "Cohort",
        "Patient",
        "Kinase",
        "iota",
        "sigma",
        "iota_norm",
        "sigma_norm",
        "directional_influence_score",
        "bypassability",
    ]
    if len(node_df) == 0:
        metrics = pd.DataFrame(columns=metric_cols)
    else:
        metrics = node_df[metric_cols].copy()

    ranked = metrics.merge(
        active_df,
        left_on=["Cohort", "Patient", "Kinase"],
        right_on=["Cohort", "Patient", "kinase"],
        how="right",
    )
    ranked = ranked[
        [
            "Cohort",
            "Patient",
            "kinase",
            "activity",
            "iota",
            "sigma",
            "iota_norm",
            "sigma_norm",
            "directional_influence_score",
            "bypassability",
        ]
    ].copy()
    ranked = ranked.rename(columns={"Patient": "cell"})

    ranked["A"] = ranked.groupby("cell")["activity"].transform(_percentile)

    ranked["D"] = 0.5
    dis_valid = ranked["directional_influence_score"].notna()
    if dis_valid.any():
        ranked.loc[dis_valid, "D"] = (
            ranked.loc[dis_valid].groupby("cell")["directional_influence_score"].transform(_percentile)
        )

    bypass_for_rank = ranked["bypassability"].copy()
    fill_zero = (
        ranked["directional_influence_score"].notna()
        & ranked["iota"].eq(0)
        & bypass_for_rank.isna()
    )
    bypass_for_rank.loc[fill_zero] = 0.0
    ranked["B"] = 0.5
    bypass_valid = bypass_for_rank.notna()
    if bypass_valid.any():
        ranked.loc[bypass_valid, "B"] = (
            bypass_for_rank.loc[bypass_valid]
            .groupby(ranked.loc[bypass_valid, "cell"])
            .transform(lambda values: _percentile(-values))
        )

    scores = {
        "A_only": ranked["A"],
        "A_D": (weight_a / (weight_a + weight_d)) * ranked["A"]
        + (weight_d / (weight_a + weight_d)) * ranked["D"],
        "A_D_B": weight_a * ranked["A"] + weight_d * ranked["D"] + weight_b * ranked["B"],
    }
    for name, score in scores.items():
        ranked[f"score_{name}"] = score.round(12)
        ranked[f"rank_{name}"] = ranked.groupby("cell")[f"score_{name}"].rank(
            ascending=False, method="average"
        )
    return ranked[RANKING_COLUMNS]


def run_activity_matrix(
    activity: pd.DataFrame,
    *,
    cohort: str,
    id2gene: dict[str, str] | None = None,
    core_net: pd.DataFrame | None = None,
    bridge_paths: dict[str, pd.DataFrame] | None = None,
    threshold: float = ACTIVITY_THRESHOLD,
    top_n: int = TOP_N,
    interactions: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """对一张活性矩阵计算网络指标和 rerank。

    返回 (node_metrics, rankings, active_kinases)。
    """
    if id2gene is None:
        id2gene = load_gene_map()
    if bridge_paths is None:
        if core_net is None:
            if interactions is None:
                interactions = pd.read_parquet(INTERACTION_PATH)
            core_net = build_core_network(interactions, id2gene)
        bridge_paths = build_bridge_paths(core_net)

    active = select_active_kinases(
        activity, id2gene, cohort=cohort, threshold=threshold, top_n=top_n
    )
    paths = build_patient_path_table(active, bridge_paths, id2gene)
    node_df = calculate_node_metrics(paths)
    rankings = rerank_fixed_weights(active, node_df)
    return node_df, rankings, active


def load_five_cancer_activities(
    activity_pickle: Path = ACTIVITY_PICKLE,
    case_table: Path = CASE_TABLE,
) -> dict[str, pd.DataFrame]:
    """读取五个癌种的活性矩阵，列顺序与病例表中的 Case_ID 一致。"""
    case_tumor = pd.read_csv(case_table, index_col=0)
    with activity_pickle.open("rb") as handle:
        activity_by_cohort = pickle.load(handle)

    activities = {}
    for cohort in case_tumor["Cancer_Type"].drop_duplicates().tolist():
        case_ids = case_tumor.loc[case_tumor["Cancer_Type"] == cohort, "Case_ID"].tolist()
        matrix = activity_by_cohort[cohort].loc[:, case_ids]
        activities[cohort] = matrix
    return activities


def run_cohorts(
    activities: dict[str, pd.DataFrame],
    **kwargs,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """对多张活性矩阵使用同一套激酶网络，分别计算后按输入顺序拼接。"""
    id2gene = kwargs.pop("id2gene", None) or load_gene_map()
    interactions = kwargs.pop("interactions", None)
    if interactions is None:
        interactions = pd.read_parquet(INTERACTION_PATH)
    core_net = build_core_network(interactions, id2gene)
    bridge_paths = build_bridge_paths(core_net)
    print(
        "桥接通路:",
        {name: len(frame) for name, frame in bridge_paths.items()},
        flush=True,
    )

    node_frames = []
    ranking_frames = []
    active_frames = []
    for cohort, activity in activities.items():
        print(f"计算 {cohort}: {activity.shape[1]} 个病人", flush=True)
        node_df, rankings, active = run_activity_matrix(
            activity,
            cohort=cohort,
            id2gene=id2gene,
            core_net=core_net,
            bridge_paths=bridge_paths,
            **kwargs,
        )
        print(
            f"  活跃激酶 {len(active)} 行 / {active['Patient'].nunique() if len(active) else 0} 人; "
            f"网络指标 {len(node_df)} 行 / {node_df['Patient'].nunique() if len(node_df) else 0} 人; "
            f"rerank {len(rankings)} 行",
            flush=True,
        )
        node_frames.append(node_df)
        ranking_frames.append(rankings)
        active_frames.append(active)

    node_out = pd.concat(node_frames, ignore_index=True) if node_frames else pd.DataFrame()
    ranking_out = pd.concat(ranking_frames, ignore_index=True) if ranking_frames else pd.DataFrame()
    active_out = pd.concat(active_frames, ignore_index=True) if active_frames else pd.DataFrame()
    return node_out, ranking_out, active_out


def _is_missing(value) -> bool:
    if value is None:
        return True
    if isinstance(value, (list, dict, tuple, set, np.ndarray)):
        return False
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def _normalize_missing(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    for column in out.columns:
        if out[column].dtype == object:
            out[column] = out[column].map(lambda value: None if _is_missing(value) else value)
    return out


def compare_frames(
    new: pd.DataFrame,
    reference: pd.DataFrame,
    keys: list[str],
    numeric_atol: float = 1e-8,
) -> dict:
    """按键对齐后比较两个表。返回差异摘要。"""
    new_s = new.sort_values(keys).reset_index(drop=True)
    ref_s = reference.sort_values(keys).reset_index(drop=True)
    report = {"n_new": len(new_s), "n_reference": len(ref_s), "key_equal": False, "columns": {}}
    if list(new_s[keys].itertuples(index=False, name=None)) != list(ref_s[keys].itertuples(index=False, name=None)):
        new_keys = set(map(tuple, new_s[keys].to_numpy()))
        ref_keys = set(map(tuple, ref_s[keys].to_numpy()))
        report["only_new"] = len(new_keys - ref_keys)
        report["only_reference"] = len(ref_keys - new_keys)
        report["only_new_examples"] = list(new_keys - ref_keys)[:5]
        report["only_reference_examples"] = list(ref_keys - new_keys)[:5]
        return report

    report["key_equal"] = True
    shared = [column for column in reference.columns if column in new.columns]
    for column in shared:
        if column in keys:
            continue
        left = new_s[column]
        right = ref_s[column]
        if pd.api.types.is_numeric_dtype(left) and pd.api.types.is_numeric_dtype(right):
            left_num = pd.to_numeric(left, errors="coerce").to_numpy(dtype=float)
            right_num = pd.to_numeric(right, errors="coerce").to_numpy(dtype=float)
            both_missing = np.isnan(left_num) & np.isnan(right_num)
            mismatch = np.isnan(left_num) ^ np.isnan(right_num)
            delta = np.abs(left_num - right_num)
            delta[both_missing] = 0
            bad = mismatch | (~both_missing & (delta > numeric_atol))
            report["columns"][column] = {
                "n_mismatch": int(bad.sum()),
                "max_abs": float(np.nanmax(delta)) if len(delta) else 0.0,
            }
        else:
            left_n = _normalize_missing(pd.DataFrame({column: left}))[column]
            right_n = _normalize_missing(pd.DataFrame({column: right}))[column]
            nested = left_n.map(lambda value: isinstance(value, (list, dict, tuple, np.ndarray)))
            nested = nested | right_n.map(
                lambda value: isinstance(value, (list, dict, tuple, np.ndarray))
            )
            if nested.any():
                equal = pd.Series(
                    [_nested_equal(a, b) for a, b in zip(left_n.tolist(), right_n.tolist())],
                    index=left_n.index,
                )
            else:
                equal = left_n.eq(right_n) | (left_n.map(_is_missing) & right_n.map(_is_missing))
            report["columns"][column] = {"n_mismatch": int((~equal).sum())}
    report["n_mismatch_columns"] = sum(
        item["n_mismatch"] > 0 for item in report["columns"].values()
    )
    return report


def _canonicalize(value):
    """把列表、字典和数组收成可比较的嵌套 tuple，缺失值统一成 None。"""
    if isinstance(value, np.ndarray):
        return _canonicalize(value.tolist())
    if isinstance(value, dict):
        # parquet 会把各行字典键的并集补成空值，比较时只保留真正写下的条目。
        items = [
            (str(key), _canonicalize(item))
            for key, item in value.items()
            if not _is_missing(item)
        ]
        return tuple(sorted(items))
    if isinstance(value, (list, tuple)):
        return tuple(_canonicalize(item) for item in value)
    if isinstance(value, (np.floating, float)):
        if np.isnan(value):
            return None
        return float(value)
    if isinstance(value, (np.integer, int)) and not isinstance(value, bool):
        return int(value)
    if _is_missing(value):
        return None
    return value


def _nested_equal(left, right) -> bool:
    return _canonicalize(left) == _canonicalize(right)


def reproduce_five_cancers() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    activities = load_five_cancer_activities()
    return run_cohorts(activities)


def _print_comparison(title: str, report: dict) -> None:
    print(
        f"{title}: 键一致={report['key_equal']} "
        f"行数 {report['n_new']}/{report['n_reference']}",
        flush=True,
    )
    if report["key_equal"]:
        bad = {name: info for name, info in report["columns"].items() if info["n_mismatch"]}
        print("  不一致列:", bad if bad else "无", flush=True)
    else:
        print("  只在新结果中", report.get("only_new"), report.get("only_new_examples"), flush=True)
        print("  只在参考结果中", report.get("only_reference"), report.get("only_reference_examples"), flush=True)


def verify_saved_results() -> None:
    """用五个癌种的活性矩阵重算，并与已经保存的网络指标、rerank 对照。"""
    print("== 按同一套 Top10 重算网络指标和 rerank ==", flush=True)
    node_df, rankings, _active = reproduce_five_cancers()
    reference_node = pd.read_parquet(RESULT_DIR / "all_patient_node_df_top10.parquet")
    reference_rank = pd.read_csv(RESULT_DIR / "all_patient_fixed_weight_rankings.csv")
    _print_comparison(
        "网络指标",
        compare_frames(node_df, reference_node, ["Cohort", "Patient", "Kinase"]),
    )
    _print_comparison(
        "rerank",
        compare_frames(rankings, reference_rank, ["Cohort", "cell", "kinase"]),
    )

    saved_active_path = RESULT_DIR / "active_kinase_df_top10.parquet"
    if not saved_active_path.exists():
        return
    print("== 用当时保存的活跃激酶重算，检查指标函数本身 ==", flush=True)
    id2gene = load_gene_map()
    interactions = pd.read_parquet(
        INTERACTION_PATH,
        columns=[
            "source",
            "target",
            "consensus_direction",
            "consensus_stimulation",
            "consensus_inhibition",
        ],
    )
    bridge_paths = build_bridge_paths(build_core_network(interactions, id2gene))
    saved_active = pd.read_parquet(saved_active_path)
    case_tumor = pd.read_csv(CASE_TABLE, index_col=0)
    keep_cases = set(zip(case_tumor["Cancer_Type"], case_tumor["Case_ID"]))
    saved_active = saved_active[
        saved_active.apply(lambda row: (row["Cohort"], row["Patient"]) in keep_cases, axis=1)
    ].copy()
    historical_node = calculate_node_metrics(
        build_patient_path_table(saved_active, bridge_paths, id2gene)
    )
    _print_comparison(
        "历史活跃激酶 -> 网络指标",
        compare_frames(historical_node, reference_node, ["Cohort", "Patient", "Kinase"]),
    )
    activities = load_five_cancer_activities()
    current_active = pd.concat(
        [
            select_active_kinases(activity, id2gene, cohort=cohort)
            for cohort, activity in activities.items()
        ],
        ignore_index=True,
    )
    historical_rank = rerank_fixed_weights(current_active, historical_node)
    _print_comparison(
        "历史网络指标 + 当前 Top10 -> rerank",
        compare_frames(historical_rank, reference_rank, ["Cohort", "cell", "kinase"]),
    )


def _read_activity_matrix(path: Path) -> pd.DataFrame:
    if path.suffix == ".parquet":
        activity = pd.read_parquet(path)
    elif path.suffix == ".pkl":
        activity = pd.read_pickle(path)
    else:
        activity = pd.read_csv(path, index_col=0)
    if not isinstance(activity, pd.DataFrame):
        raise TypeError("活性输入必须是行=UniProt、列=病人的表。")
    return activity


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="从激酶活性矩阵计算病人网络指标和固定权重 rerank。"
    )
    parser.add_argument("--activity", type=Path, help="活性矩阵，行是 UniProt，列是病人。")
    parser.add_argument("--cohort", default="input", help="与 --activity 一起使用的队列名。")
    parser.add_argument("--node-out", type=Path, help="网络指标输出 parquet。")
    parser.add_argument("--rank-out", type=Path, help="rerank 输出 csv。")
    args = parser.parse_args()

    if args.activity is None:
        verify_saved_results()
    else:
        node_df, rankings, _active = run_activity_matrix(
            _read_activity_matrix(args.activity),
            cohort=args.cohort,
        )
        if args.node_out is not None:
            args.node_out.parent.mkdir(parents=True, exist_ok=True)
            node_df.to_parquet(args.node_out, index=False)
        if args.rank_out is not None:
            args.rank_out.parent.mkdir(parents=True, exist_ok=True)
            rankings.to_csv(args.rank_out, index=False)
        print(
            f"{args.cohort}: 网络指标 {len(node_df)} 行，rerank {len(rankings)} 行",
            flush=True,
        )
