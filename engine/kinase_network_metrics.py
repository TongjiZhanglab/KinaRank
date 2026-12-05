"""
kinase_network_metrics.py

Patient-specific signed causal kinase-network metrics.

Implemented metrics
-------------------
1. Pair-level PBR metrics
   omega_ij = sum_p 1 / l_p
   pi_ij    = sum_p sign(p) / l_p

2. Node-level PBR metrics
   iota_i   = sum_j pi_ij * omega_ij
   sigma_i  = sum_j pi_ji * omega_ji

3. Directional influence score
   x = normalized iota
   y = normalized sigma

   directional_influence_score
       = x * |x| / sqrt(x^2 + y^2)

   This is the signed x-axis projection used in the current project:
   large positive values indicate strong positive outgoing influence with
   relatively low susceptibility; large negative values indicate strong
   negative outgoing influence with relatively low susceptibility.

4. Pair-balanced, length-weighted control metrics

   For an active-kinase pair s -> t and candidate kinase X:

       D_st(X) =
           sum_{p in P_st} [ I(X internal to p) / l_p ]
           ------------------------------------------------
           sum_{p in P_st} [ 1 / l_p ]

   For all reachable active-kinase pairs R_X with s != X and t != X:

       coverage_X =
           #{(s,t) in R_X : D_st(X) > 0} / |R_X|

       dependency_X =
           mean D_st(X) over pairs with D_st(X) > 0

       control_score_X =
           mean D_st(X) over all pairs in R_X
         = coverage_X * dependency_X

5. Cascade-aware, length-weighted, internally node-independent bypassability

   For candidate kinase X and each active downstream kinase t:

       W_Xt = sum_{p in P_Xt} 1 / l_p

   An active-kinase skeleton is first constructed. A skeleton edge u -> v
   exists only when a path from active u to active v has no other active
   kinase among its internal nodes. Thus inactive bridges are compressed,
   but an active kinase is never skipped.

   Original indegree-zero active kinases are fixed as externally supported.
   After deleting X in round 0, every subsequent round synchronously removes
   all non-root active kinases that have no surviving predecessor. Feedback
   cycles therefore survive only when their remaining nodes continue to
   provide mutual predecessor support; no SCC rule or feedback seed is used.

   After excluding paths that use X, each candidate path is truncated to its
   most downstream surviving active kinase before t. The truncated paths are
   deduplicated by their complete node sequence and reweighted by their new
   length. Paths containing a collapsed active kinase after that source are
   removed. Let I be a set of the resulting paths that do not share internal
   nodes. The target t itself is allowed but cannot be its own source. The
   independent alternative strength is:

       A_ind_Xt = max_I sum_{p in I} 1 / l_p

       B_Xt = min(A_ind_Xt / W_Xt, 1)

   The node score is weighted by the original X -> t strength:

       bypassability_X = sum_t W_Xt * B_Xt / sum_t W_Xt

Notes
-----
- Path length l_p is the number of edges, i.e. len(path_nodes) - 1.
- Path signs should be +1 for activating/positive paths and -1 for
  inhibitory/negative paths. If only edge signs are available, the path sign
  is their product.
- By default, Control is scored only for nodes that appear as source/target
  endpoints somewhere in the patient network ("endpoints"), which matches
  the current active-kinase use case.
"""

from __future__ import annotations

import ast
import re
from collections import defaultdict
from typing import Iterable, Sequence

import numpy as np
import pandas as pd


__all__ = [
    "prepare_path_dataframe",
    "calculate_pbr_pair_metrics",
    "calculate_pbr_node_metrics",
    "calculate_directional_influence_score",
    "calculate_control_metrics",
    "calculate_deletion_support_metrics",
    "calculate_bypassability_metrics",
    "calculate_all_network_metrics",
]


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def _parse_sequence(value) -> list:
    """Parse a path/sign sequence stored as a list, tuple, array, or string."""
    if isinstance(value, (list, tuple, np.ndarray, pd.Series)):
        return list(value)

    if pd.isna(value):
        return []

    if isinstance(value, str):
        text = value.strip()
        if not text:
            return []

        # Python-list-like representation: "['A', 'B', 'C']"
        if text.startswith("[") and text.endswith("]"):
            try:
                parsed = ast.literal_eval(text)
                if isinstance(parsed, (list, tuple)):
                    return list(parsed)
            except (ValueError, SyntaxError):
                pass

        # Common path separators.
        if "->" in text:
            return [x.strip() for x in text.split("->") if x.strip()]
        if ">" in text:
            return [x.strip() for x in text.split(">") if x.strip()]
        if "|" in text:
            return [x.strip() for x in text.split("|") if x.strip()]
        if ";" in text:
            return [x.strip() for x in text.split(";") if x.strip()]
        if "," in text:
            return [x.strip() for x in text.split(",") if x.strip()]

        # Last resort: whitespace-delimited sequence.
        parts = [x for x in re.split(r"\s+", text) if x]
        return parts

    return [value]


def _coerce_sign(value) -> int:
    """Convert a sign representation to +1 or -1."""
    if isinstance(value, (bool, np.bool_)):
        return 1 if value else -1

    if isinstance(value, (int, float, np.integer, np.floating)):
        if pd.isna(value):
            raise ValueError("Encountered missing path/edge sign.")
        return 1 if float(value) > 0 else -1

    text = str(value).strip().lower()

    positive = {
        "+", "+1", "1", "positive", "pos", "activation", "activate",
        "activating", "stimulation", "stimulates", "up",
    }
    negative = {
        "-", "-1", "negative", "neg", "inhibition", "inhibit",
        "inhibitory", "repression", "represses", "down",
    }

    if text in positive:
        return 1
    if text in negative:
        return -1

    # Numeric strings such as "1.0" / "-1.0".
    try:
        return 1 if float(text) > 0 else -1
    except ValueError as exc:
        raise ValueError(f"Cannot interpret sign value: {value!r}") from exc


def _maxabs_normalize(values: pd.Series) -> pd.Series:
    denom = values.abs().max()
    if pd.isna(denom) or denom == 0:
        return pd.Series(0.0, index=values.index)
    return values / denom


def _zscore(values: pd.Series) -> pd.Series:
    std = values.std(ddof=0)
    if pd.isna(std) or std == 0:
        return pd.Series(0.0, index=values.index)
    return (values - values.mean()) / std


# ---------------------------------------------------------------------
# Path preparation
# ---------------------------------------------------------------------

def prepare_path_dataframe(
    path_df: pd.DataFrame,
    *,
    path_col: str = "Path_genes",
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    path_sign_col: str | None = "Path_sign",
    edge_signs_col: str | None = None,
    path_length_col: str | None = None,
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    lmax: int | None = 5,
) -> pd.DataFrame:
    """
    Standardize path nodes, lengths, signs, and inverse-length weights.

    Sign input
    ----------
    Preferred:
        path_sign_col = "Path_sign"
        with values +1/-1 or equivalent strings.

    Alternative:
        set path_sign_col=None and edge_signs_col="<column>"
        where each row contains the signs of the edges on that path.
        The path sign is calculated as the product of the edge signs.
    """
    required = [*group_cols, path_col, source_col, target_col]
    missing = [c for c in required if c not in path_df.columns]
    if missing:
        raise KeyError(f"Missing required columns: {missing}")

    df = path_df.copy()

    # Parse nodes.
    df["_path_nodes"] = df[path_col].map(_parse_sequence)

    # Fill path nodes from endpoints for simple direct edges if needed.
    empty_mask = df["_path_nodes"].map(len).eq(0)
    if empty_mask.any():
        df.loc[empty_mask, "_path_nodes"] = df.loc[empty_mask].apply(
            lambda r: [r[source_col], r[target_col]], axis=1
        )

    # Ensure endpoints are included if a path string only contains intermediates.
    def _fix_endpoints(row):
        nodes = list(row["_path_nodes"])
        source = row[source_col]
        target = row[target_col]

        if not nodes:
            return [source, target]
        if nodes[0] != source:
            nodes = [source] + nodes
        if nodes[-1] != target:
            nodes = nodes + [target]
        return nodes

    df["_path_nodes"] = df.apply(_fix_endpoints, axis=1)

    # Path length = number of edges.
    if path_length_col is not None and path_length_col in df.columns:
        df["_path_length"] = pd.to_numeric(df[path_length_col], errors="coerce")
    else:
        df["_path_length"] = df["_path_nodes"].map(lambda x: max(len(x) - 1, 0))

    if df["_path_length"].isna().any():
        raise ValueError("Some path lengths could not be determined.")
    if (df["_path_length"] <= 0).any():
        raise ValueError("All paths must contain at least one edge.")

    # Path sign.
    if path_sign_col is not None and path_sign_col in df.columns:
        df["_path_sign"] = df[path_sign_col].map(_coerce_sign)

    elif edge_signs_col is not None and edge_signs_col in df.columns:
        def _edge_sign_product(value):
            signs = _parse_sequence(value)
            if not signs:
                raise ValueError("Encountered an empty edge-sign sequence.")
            product = 1
            for sign in signs:
                product *= _coerce_sign(sign)
            return int(product)

        df["_path_sign"] = df[edge_signs_col].map(_edge_sign_product)

    else:
        raise KeyError(
            "No usable sign information found. Provide either "
            f"path_sign_col={path_sign_col!r} or edge_signs_col."
        )

    if lmax is not None:
        df = df.loc[df["_path_length"] <= lmax].copy()

    df["_path_weight"] = 1.0 / df["_path_length"].astype(float)

    # Human-readable path annotations retained for downstream QC / plotting.
    df["Path_length"] = df["_path_length"].astype(int)
    df["Path_sign_numeric"] = df["_path_sign"].astype(int)
    df["Path_direction"] = np.where(
        df["_path_sign"] > 0,
        "positive",
        "negative",
    )
    df["Path_weight"] = df["_path_weight"].astype(float)
    df["Internal_nodes"] = df["_path_nodes"].map(lambda x: list(x[1:-1]))
    df["N_internal_nodes"] = df["Internal_nodes"].map(len)

    return df


# ---------------------------------------------------------------------
# PBR pair-level metrics: omega_ij and pi_ij
# ---------------------------------------------------------------------

def calculate_pbr_pair_metrics(
    path_df: pd.DataFrame,
    *,
    path_col: str = "Path_genes",
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    path_sign_col: str | None = "Path_sign",
    edge_signs_col: str | None = None,
    path_length_col: str | None = None,
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    lmax: int | None = 5,
) -> pd.DataFrame:
    """
    Calculate pair-level PBR metrics.

    omega_ij = sum_p 1/l_p
    pi_ij    = sum_p sign(p)/l_p
    """
    df = prepare_path_dataframe(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
    )

    df["_signed_path_weight"] = df["_path_sign"] * df["_path_weight"]

    keys = [*group_cols, source_col, target_col]

    pair_df = (
        df.groupby(keys, dropna=False)
        .agg(
            omega_ij=("_path_weight", "sum"),
            pi_ij=("_signed_path_weight", "sum"),
            n_paths=("_path_weight", "size"),
            n_positive_paths=("_path_sign", lambda x: int((x > 0).sum())),
            n_negative_paths=("_path_sign", lambda x: int((x < 0).sum())),
            min_path_length=("_path_length", "min"),
            max_path_length=("_path_length", "max"),
        )
        .reset_index()
    )

    return pair_df


# ---------------------------------------------------------------------
# PBR node-level metrics: iota and sigma
# ---------------------------------------------------------------------

def calculate_pbr_node_metrics(
    pair_df: pd.DataFrame,
    *,
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    group_cols: Sequence[str] = ("Cohort", "Patient"),
) -> pd.DataFrame:
    """
    Aggregate pair-level PBR scores to node-level influence/susceptibility.

    iota_X  = sum_j pi_Xj * omega_Xj
    sigma_X = sum_i pi_iX * omega_iX
    """
    required = [*group_cols, source_col, target_col, "omega_ij", "pi_ij"]
    missing = [c for c in required if c not in pair_df.columns]
    if missing:
        raise KeyError(f"Missing required columns: {missing}")

    df = pair_df.copy()
    df["_pair_contribution"] = df["pi_ij"] * df["omega_ij"]

    outgoing = (
        df.groupby([*group_cols, source_col], dropna=False)["_pair_contribution"]
        .sum()
        .rename("iota")
        .reset_index()
        .rename(columns={source_col: "Kinase"})
    )

    incoming = (
        df.groupby([*group_cols, target_col], dropna=False)["_pair_contribution"]
        .sum()
        .rename("sigma")
        .reset_index()
        .rename(columns={target_col: "Kinase"})
    )

    node_df = outgoing.merge(
        incoming,
        on=[*group_cols, "Kinase"],
        how="outer",
    )

    node_df[["iota", "sigma"]] = node_df[["iota", "sigma"]].fillna(0.0)

    return node_df


# ---------------------------------------------------------------------
# Directional influence score
# ---------------------------------------------------------------------

def calculate_directional_influence_score(
    node_df: pd.DataFrame,
    *,
    iota_col: str = "iota",
    sigma_col: str = "sigma",
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    normalization: str = "maxabs",
    eps: float = 1e-12,
) -> pd.DataFrame:
    """
    Add normalized iota/sigma and directional_influence_score.

    Score:
        iota_norm      = normalized iota (magnitude + sign of outgoing
                          influence, relative to other nodes in the group)
        cos_theta_raw  = |iota_raw| / sqrt(iota_raw^2 + sigma_raw^2)
                          (acute angle between the node's own RAW (iota,
                          sigma) vector and the x-axis; always >= 0)

        score = iota_norm * cos_theta_raw

    Design rationale: iota and sigma are on the same units for a given
    node (both built from the same pi_ij/omega_ij path-weighting scheme),
    so comparing a node's own raw iota to its own raw sigma to gauge
    "how purely upstream/activating is this node" needs no cross-node
    rescaling. Reserving the (potentially very different) within-group
    max/z-score normalization for the magnitude term only (iota_norm)
    avoids two failure modes:
      - Two independently-normalized axes (iota_norm, sigma_norm) can be
        on different effective scales whenever max(|iota|) != max(|sigma|)
        in the group, which distorts the angle for every node even though
        it has nothing to do with that node's own balance.
      - A perfect pure source (sigma_raw == 0) would otherwise get its
        score compressed just because some unrelated node elsewhere in
        the group has a very large sigma.

    normalization
    -------------
    "maxabs" : divide each metric by its within-group maximum absolute value.
               Preserves zero and sign; recommended default.
    "zscore" : within-group z-score.
    "none"   : use raw iota/sigma values (iota_norm == iota_raw, so this is
               numerically identical to the classic x*|x|/sqrt(x^2+y^2)
               formulation on raw values).
    """
    required = [*group_cols, iota_col, sigma_col]
    missing = [c for c in required if c not in node_df.columns]
    if missing:
        raise KeyError(f"Missing required columns: {missing}")

    out = node_df.copy()

    if normalization not in {"maxabs", "zscore", "none"}:
        raise ValueError("normalization must be 'maxabs', 'zscore', or 'none'.")

    if normalization == "none":
        out["iota_norm"] = out[iota_col].astype(float)
        out["sigma_norm"] = out[sigma_col].astype(float)

    else:
        normalizer = _maxabs_normalize if normalization == "maxabs" else _zscore

        out["iota_norm"] = (
            out.groupby(list(group_cols), dropna=False, group_keys=False)[iota_col]
            .transform(normalizer)
        )
        out["sigma_norm"] = (
            out.groupby(list(group_cols), dropna=False, group_keys=False)[sigma_col]
            .transform(normalizer)
        )

    iota_raw = out[iota_col].to_numpy(dtype=float)
    sigma_raw = out[sigma_col].to_numpy(dtype=float)
    iota_norm = out["iota_norm"].to_numpy(dtype=float)

    radius_raw = np.sqrt(iota_raw * iota_raw + sigma_raw * sigma_raw)

    cos_theta_raw = np.divide(
        np.abs(iota_raw),
        radius_raw,
        out=np.zeros_like(iota_raw, dtype=float),
        where=radius_raw > eps,
    )

    out["directional_influence_score"] = iota_norm * cos_theta_raw

    return out


# ---------------------------------------------------------------------
# Pair-balanced, length-weighted Control / Coverage / Dependency
# ---------------------------------------------------------------------

def calculate_control_metrics(
    path_df: pd.DataFrame,
    *,
    path_col: str = "Path_genes",
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    path_sign_col: str | None = "Path_sign",
    edge_signs_col: str | None = None,
    path_length_col: str | None = None,
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    lmax: int | None = 5,
    candidate_nodes: str | Iterable[str] = "endpoints",
    return_pair_level: bool = False,
    polarity_eps: float = 1e-9,
):
    """
    Calculate pair-balanced, length-weighted control metrics.

    For each reachable active-kinase pair s -> t:

        D_st(X) =
            sum_{paths through X} 1/l
            ------------------------
            sum_{all paths} 1/l

    Only INTERNAL occurrences of X count.

    For each candidate X, pairs with s == X or t == X are excluded:

        coverage_X   = fraction of eligible reachable pairs with D_st(X) > 0
        dependency_X = mean D_st(X) among covered pairs
        control_X    = mean D_st(X) among all eligible reachable pairs

    Therefore:
        control_X = coverage_X * dependency_X

    Additionally, control_polarity_X captures whether the paths through
    which X exerts control are net activating or net inhibitory:

        control_polarity_X =
            sum_{eligible pairs} sum_{paths through X} sign(p)/l_p
            --------------------------------------------------------
            sum_{eligible pairs} sum_{paths through X} 1/l_p

    Range [-1, 1]; positive means X mostly participates in activating
    paths, negative means mostly inhibitory paths, 0 means no coverage or
    an even mix. control_dominant_direction buckets this into
    "positive"/"negative"/"balanced".

    candidate_nodes
    ---------------
    "endpoints" : score nodes appearing as a source/target somewhere in the
                  group. Recommended for active-kinase networks.
    "all"       : score every node appearing anywhere in a path.
    iterable    : explicitly provide candidate node names.

    return_pair_level
    -----------------
    False -> return node-level DataFrame.
    True  -> return (node-level DataFrame, pair-level dependency DataFrame).
    """
    df = prepare_path_dataframe(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
    )

    node_records = []
    pair_records = []

    grouper = list(group_cols)
    grouped = df.groupby(grouper, dropna=False, sort=False)

    for group_key, gdf in grouped:
        if not isinstance(group_key, tuple):
            group_key = (group_key,)
        group_info = dict(zip(group_cols, group_key))

        # Aggregate total path weight and through-X path weight for each pair.
        pair_data: dict[tuple, dict] = {}

        # Columns starting with an underscore (e.g. "_path_nodes") get
        # renamed to positional names by itertuples(), which breaks
        # getattr() lookups. Select the needed columns explicitly and
        # iterate over plain tuples instead to avoid relying on attribute
        # names.
        row_cols = [
            source_col,
            target_col,
            "_path_nodes",
            "_path_weight",
            "_path_sign",
        ]
        for source, target, nodes, weight, sign in gdf[row_cols].itertuples(
            index=False, name=None
        ):
            weight = float(weight)
            signed_weight = float(sign) * weight

            pair = (source, target)
            if pair not in pair_data:
                pair_data[pair] = {
                    "total_weight": 0.0,
                    "through_weight": {},
                    "through_signed_weight": {},
                }

            pair_data[pair]["total_weight"] += weight

            # Internal node = exclude source and target.
            internal_nodes = set(nodes[1:-1])

            for x in internal_nodes:
                pair_data[pair]["through_weight"][x] = (
                    pair_data[pair]["through_weight"].get(x, 0.0) + weight
                )
                pair_data[pair]["through_signed_weight"][x] = (
                    pair_data[pair]["through_signed_weight"].get(x, 0.0)
                    + signed_weight
                )

        # Candidate nodes.
        if isinstance(candidate_nodes, str):
            if candidate_nodes == "endpoints":
                candidates = set(gdf[source_col]).union(set(gdf[target_col]))
            elif candidate_nodes == "all":
                candidates = set()
                for nodes in gdf["_path_nodes"]:
                    candidates.update(nodes)
            else:
                raise ValueError(
                    "candidate_nodes must be 'endpoints', 'all', or an iterable."
                )
        else:
            candidates = set(candidate_nodes)

        for x in sorted(candidates, key=str):
            eligible_dependencies = []
            total_through_weight = 0.0
            total_through_signed_weight = 0.0

            for (source, target), pdata in pair_data.items():
                # X is not allowed to be source or target of the pair it controls.
                if source == x or target == x:
                    continue

                total_weight = pdata["total_weight"]
                through_weight = pdata["through_weight"].get(x, 0.0)
                through_signed_weight = pdata["through_signed_weight"].get(x, 0.0)

                dependency_st = (
                    through_weight / total_weight if total_weight > 0 else 0.0
                )
                eligible_dependencies.append(dependency_st)
                total_through_weight += through_weight
                total_through_signed_weight += through_signed_weight

                if return_pair_level:
                    pair_records.append(
                        {
                            **group_info,
                            "Kinase": x,
                            source_col: source,
                            target_col: target,
                            "pair_dependency": dependency_st,
                            "pair_total_path_weight": total_weight,
                            "pair_through_path_weight": through_weight,
                            "pair_through_signed_path_weight": through_signed_weight,
                        }
                    )

            n_reachable_pairs = len(eligible_dependencies)

            control_polarity = (
                total_through_signed_weight / total_through_weight
                if total_through_weight > 0
                else 0.0
            )
            if control_polarity > polarity_eps:
                control_dominant_direction = "positive"
            elif control_polarity < -polarity_eps:
                control_dominant_direction = "negative"
            else:
                control_dominant_direction = "balanced"

            if n_reachable_pairs == 0:
                coverage = 0.0
                dependency = 0.0
                control_score = 0.0
                n_controlled_pairs = 0

            else:
                deps = np.asarray(eligible_dependencies, dtype=float)
                covered = deps > 0

                n_controlled_pairs = int(covered.sum())
                coverage = n_controlled_pairs / n_reachable_pairs
                dependency = float(deps[covered].mean()) if covered.any() else 0.0
                control_score = float(deps.mean())

            node_records.append(
                {
                    **group_info,
                    "Kinase": x,
                    "control_score": control_score,
                    "coverage": coverage,
                    "dependency": dependency,
                    "control_polarity": control_polarity,
                    "control_dominant_direction": control_dominant_direction,
                    "n_reachable_pairs": n_reachable_pairs,
                    "n_controlled_pairs": n_controlled_pairs,
                }
            )

    node_result = pd.DataFrame(node_records)

    if not node_result.empty:
        # Numerical QC for the exact decomposition.
        node_result["control_from_components"] = (
            node_result["coverage"] * node_result["dependency"]
        )
        node_result["control_decomposition_error"] = (
            node_result["control_score"] - node_result["control_from_components"]
        ).abs()

    if return_pair_level:
        return node_result, pd.DataFrame(pair_records)

    return node_result


# ---------------------------------------------------------------------
# Synchronous loss-of-upstream-support cascade on the strict skeleton
# ---------------------------------------------------------------------

def _build_active_kinase_skeleton(
    prepared_group_df: pd.DataFrame,
    active_nodes: Iterable,
):
    """Build the strict active-kinase skeleton for one patient/group.

    For every full path, consecutive active kinases along that path are
    connected. Consequently, each resulting edge is backed by a path segment
    whose internal nodes contain no active kinase. For example, the path
    ``A(active) -> B(active) -> C(active)`` contributes ``A -> B`` and
    ``B -> C``, never ``A -> C``.

    The graph is deliberately topology-only: signs and path weights remain in
    the full path table and are used later by the bypass-strength calculation.
    """
    active_nodes = set(active_nodes)
    graph = {node: set() for node in active_nodes}

    for nodes in prepared_group_df["_path_nodes"]:
        # Retain positions, rather than only node names, so an explicit path
        # returning to its starting active kinase can create a self-loop.
        active_positions = [
            (index, node)
            for index, node in enumerate(nodes)
            if node in active_nodes
        ]
        for (left_index, source), (right_index, target) in zip(
            active_positions,
            active_positions[1:],
        ):
            segment = tuple(nodes[left_index : right_index + 1])
            internal_active = active_nodes.intersection(segment[1:-1])
            if internal_active:
                raise AssertionError(
                    "Internal active kinase found in a skeleton edge segment."
                )

            graph[source].add(target)

    return graph


def _skeleton_edges(graph: dict) -> list[tuple]:
    return [
        (source, target)
        for source, targets in graph.items()
        for target in targets
    ]


def _deletion_support_from_skeleton(skeleton, deleted_node) -> dict:
    """Run the synchronous active-kinase cascade after deleting one node.

    Original roots are the nodes with indegree zero in the unperturbed strict
    skeleton. They remain externally supported unless the intervention target
    is the root itself. All other remaining nodes must retain at least one
    predecessor from the previous round's remaining set.

    Nodes selected during a round are removed simultaneously, so their loss
    affects eligibility only in the next round. Cycles receive no special
    treatment: they remain precisely when their members still support one
    another through surviving predecessor edges.
    """
    all_nodes = set(skeleton)
    predecessors = {node: set() for node in all_nodes}
    for source, targets in skeleton.items():
        for target in targets:
            if target in predecessors:
                predecessors[target].add(source)

    original_root_nodes = {
        node for node in all_nodes if not predecessors[node]
    }
    remaining_nodes = all_nodes.difference({deleted_node})
    protected_roots = original_root_nodes.intersection(remaining_nodes)

    cascade_rounds = []
    deletion_round_by_node = {deleted_node: 0}
    round_number = 1

    while True:
        to_remove = {
            node
            for node in remaining_nodes
            if node not in protected_roots
            and not predecessors[node].intersection(remaining_nodes)
        }
        if not to_remove:
            break

        cascade_rounds.append(to_remove)
        for node in to_remove:
            deletion_round_by_node[node] = round_number
        remaining_nodes.difference_update(to_remove)
        round_number += 1

    collapsed_nodes = all_nodes.difference(remaining_nodes).difference(
        {deleted_node}
    )
    deletion_rounds = [{deleted_node}]
    deletion_rounds.extend(cascade_rounds)

    return {
        "intervention_target": deleted_node,
        "intervention_round": 0,
        "original_root_nodes": original_root_nodes,
        "protected_original_root_nodes": protected_roots,
        "cascade_rounds": cascade_rounds,
        "deletion_rounds": deletion_rounds,
        "deletion_round_by_node": deletion_round_by_node,
        "termination_round": round_number,
        "surviving_nodes": remaining_nodes,
        "collapsed_nodes": collapsed_nodes,
    }


def _group_active_node_map(
    node_universe_df: pd.DataFrame | None,
    *,
    group_cols: Sequence[str],
    node_universe_col: str,
) -> dict[tuple, set]:
    """Create a patient/group-specific active-node lookup."""
    if node_universe_df is None:
        return {}

    required = [*group_cols, node_universe_col]
    missing = [c for c in required if c not in node_universe_df.columns]
    if missing:
        raise KeyError(f"node_universe_df is missing required columns: {missing}")

    lookup = {}
    for group_key, group_df in node_universe_df.groupby(
        list(group_cols), dropna=False, sort=False
    ):
        if not isinstance(group_key, tuple):
            group_key = (group_key,)
        lookup[group_key] = set(group_df[node_universe_col].dropna())
    return lookup


def calculate_deletion_support_metrics(
    path_df: pd.DataFrame,
    *,
    path_col: str = "Path_genes",
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    path_sign_col: str | None = "Path_sign",
    edge_signs_col: str | None = None,
    path_length_col: str | None = None,
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    lmax: int | None = 5,
    candidate_nodes: str | Iterable[str] = "endpoints",
    node_universe_df: pd.DataFrame | None = None,
    node_universe_col: str = "Gene_symbol",
) -> pd.DataFrame:
    """Report the synchronous cascade after deleting each candidate kinase.

    The diagnostic table records the intervention at round 0, the fixed set
    of original roots, every non-empty synchronous deletion round, the round
    assigned to each removed active kinase, and the final surviving/collapsed
    active-kinase sets used by :func:`calculate_bypassability_metrics`.
    """
    df = prepare_path_dataframe(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
    )
    universe_map = _group_active_node_map(
        node_universe_df,
        group_cols=group_cols,
        node_universe_col=node_universe_col,
    )
    records = []

    for group_key, gdf in df.groupby(
        list(group_cols), dropna=False, sort=False
    ):
        if not isinstance(group_key, tuple):
            group_key = (group_key,)
        group_info = dict(zip(group_cols, group_key))

        endpoint_nodes = set(gdf[source_col]).union(gdf[target_col])
        active_nodes = universe_map.get(group_key, endpoint_nodes)
        skeleton = _build_active_kinase_skeleton(gdf, active_nodes)

        if isinstance(candidate_nodes, str):
            if candidate_nodes == "endpoints":
                candidates = active_nodes
            elif candidate_nodes == "all":
                candidates = set().union(*map(set, gdf["_path_nodes"]))
            else:
                raise ValueError(
                    "candidate_nodes must be 'endpoints', 'all', or an iterable."
                )
        else:
            candidates = set(candidate_nodes)

        for x in sorted(candidates, key=str):
            support = _deletion_support_from_skeleton(skeleton, x)
            records.append(
                {
                    **group_info,
                    "Kinase": x,
                    "skeleton_edges": sorted(
                        _skeleton_edges(skeleton),
                        key=lambda e: tuple(map(str, e)),
                    ),
                    "intervention_target": support["intervention_target"],
                    "intervention_round": support["intervention_round"],
                    "original_root_nodes": _sorted_nodes(
                        support["original_root_nodes"]
                    ),
                    "protected_original_root_nodes": _sorted_nodes(
                        support["protected_original_root_nodes"]
                    ),
                    "cascade_deletion_rounds": [
                        _sorted_nodes(nodes)
                        for nodes in support["cascade_rounds"]
                    ],
                    "deletion_rounds": [
                        _sorted_nodes(nodes)
                        for nodes in support["deletion_rounds"]
                    ],
                    "deletion_round_by_node": {
                        node: support["deletion_round_by_node"][node]
                        for node in _sorted_nodes(
                            support["deletion_round_by_node"]
                        )
                    },
                    "cascade_termination_round": support[
                        "termination_round"
                    ],
                    "final_surviving_nodes": _sorted_nodes(
                        support["surviving_nodes"]
                    ),
                    "collapsed_nodes": _sorted_nodes(
                        support["collapsed_nodes"]
                    ),
                    "n_cascade_rounds": len(support["cascade_rounds"]),
                    "n_final_surviving_nodes": len(
                        support["surviving_nodes"]
                    ),
                    "n_collapsed_nodes": len(support["collapsed_nodes"]),
                }
            )

    return pd.DataFrame(records)


def _sorted_nodes(nodes: Iterable) -> list:
    return sorted(nodes, key=str)


def _cascade_qc_fields(cascade: dict) -> dict:
    """Return stable, serializable cascade fields for node-level output."""
    deletion_round_by_node = cascade["deletion_round_by_node"]
    return {
        "intervention_round": cascade["intervention_round"],
        "original_root_nodes": _sorted_nodes(cascade["original_root_nodes"]),
        "protected_original_root_nodes": _sorted_nodes(
            cascade["protected_original_root_nodes"]
        ),
        "cascade_deletion_rounds": [
            _sorted_nodes(nodes) for nodes in cascade["cascade_rounds"]
        ],
        "deletion_round_by_node": {
            node: deletion_round_by_node[node]
            for node in _sorted_nodes(deletion_round_by_node)
        },
        "cascade_termination_round": cascade["termination_round"],
        "final_surviving_nodes": _sorted_nodes(cascade["surviving_nodes"]),
        "collapsed_nodes": _sorted_nodes(cascade["collapsed_nodes"]),
        "n_original_root_nodes": len(cascade["original_root_nodes"]),
        "n_cascade_rounds": len(cascade["cascade_rounds"]),
        "n_final_surviving_nodes": len(cascade["surviving_nodes"]),
        "n_collapsed_nodes": len(cascade["collapsed_nodes"]),
    }


# ---------------------------------------------------------------------
# Cascade-aware, length-weighted, internally node-independent Bypassability
# ---------------------------------------------------------------------

def _truncate_and_deduplicate_bypass_paths(
    path_records: list[dict],
    *,
    target,
    surviving_nodes: set,
    active_nodes: set,
) -> list[dict]:
    """Canonicalize candidates at their nearest surviving source.

    For each full path ending at ``target``, retain the suffix beginning at
    the most downstream surviving active kinase before the target. Prefixes
    above that kinase no longer describe the rescue route once that surviving
    kinase is treated as the alternative source.

    A suffix is valid only when every active kinase on it other than the target
    survives the deletion cascade. Exact duplicate suffixes are represented
    once, and length/weight/internal-node fields are recomputed from the
    retained suffix before node-disjoint path selection.
    """
    canonical = {}

    for record in path_records:
        nodes = tuple(record["nodes"])
        source_index = None
        for index, node in enumerate(nodes[:-1]):
            if node in surviving_nodes:
                source_index = index

        if source_index is None:
            continue

        truncated_nodes = nodes[source_index:]
        truncated_active_nodes = frozenset(
            node for node in truncated_nodes if node in active_nodes
        )
        if not truncated_active_nodes.difference({target}).issubset(
            surviving_nodes
        ):
            continue

        length = len(truncated_nodes) - 1
        if length <= 0:
            continue

        truncated = {
            **record,
            "source": truncated_nodes[0],
            "nodes": truncated_nodes,
            "internal_nodes": frozenset(truncated_nodes[1:-1]),
            "active_nodes": truncated_active_nodes,
            "length": length,
            "weight": 1.0 / length,
        }
        canonical.setdefault(truncated_nodes, truncated)

    return list(canonical.values())


def _select_max_weight_node_disjoint_paths(path_records: list[dict]):
    """Return the exact maximum-weight set of internally disjoint paths.

    Paths may share their source and target endpoints. Only overlap between
    ``internal_nodes`` creates a conflict. For the common lmax <= 3 case,
    the exact solution reduces to direct paths, dominant one-bridge paths,
    and a maximum-weight matching among two-bridge paths. Longer paths use
    a binary MILP set-packing formulation.
    """
    if not path_records:
        return 0.0, []

    # Exact duplicate rows do not represent distinct routes.
    unique = {}
    for record in path_records:
        key = (record["source"], tuple(record["nodes"]))
        previous = unique.get(key)
        if previous is None or record["weight"] > previous["weight"]:
            unique[key] = record
    records = list(unique.values())

    max_internal = max(len(r["internal_nodes"]) for r in records)
    if max_internal <= 2:
        direct = [r for r in records if not r["internal_nodes"]]

        # A one-bridge path has weight 1/2 and dominates every longer path
        # using the same bridge (weight <= 1/3), so retaining the best path
        # for each such bridge is always part of an exact optimum.
        best_single = {}
        for record in records:
            internal = tuple(record["internal_nodes"])
            if len(internal) != 1:
                continue
            node = internal[0]
            previous = best_single.get(node)
            if previous is None or (
                record["weight"], str(record["source"]), str(record["nodes"])
            ) > (
                previous["weight"], str(previous["source"]), str(previous["nodes"])
            ):
                best_single[node] = record

        selected = [*direct, *best_single.values()]
        reserved_nodes = set(best_single)

        # Remaining two-bridge candidates form an ordinary weighted matching:
        # each internal kinase can occur in at most one selected path.
        best_edge = {}
        for record in records:
            internal = tuple(record["internal_nodes"])
            if len(internal) != 2 or reserved_nodes.intersection(internal):
                continue
            edge_key = frozenset(internal)
            previous = best_edge.get(edge_key)
            if previous is None or (
                record["weight"], str(record["source"]), str(record["nodes"])
            ) > (
                previous["weight"], str(previous["source"]), str(previous["nodes"])
            ):
                best_edge[edge_key] = record

        if best_edge:
            try:
                import networkx as nx
            except ImportError:
                # Keep the public function usable without NetworkX.
                return _select_max_weight_node_disjoint_paths_milp(records)

            graph = nx.Graph()
            edge_lookup = {}
            for edge_key, record in best_edge.items():
                u, v = tuple(edge_key)
                graph.add_edge(u, v, weight=float(record["weight"]))
                edge_lookup[frozenset((u, v))] = record

            matching = nx.algorithms.matching.max_weight_matching(
                graph,
                maxcardinality=False,
                weight="weight",
            )
            selected.extend(edge_lookup[frozenset(edge)] for edge in matching)

        strength = float(sum(r["weight"] for r in selected))
        return strength, selected

    return _select_max_weight_node_disjoint_paths_milp(records)


def _select_max_weight_node_disjoint_paths_milp(path_records: list[dict]):
    """Exact set-packing fallback for paths with more than two internals."""
    direct = [r for r in path_records if not r["internal_nodes"]]
    constrained = [r for r in path_records if r["internal_nodes"]]
    if not constrained:
        return float(sum(r["weight"] for r in direct)), direct

    try:
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import lil_matrix
    except ImportError as exc:
        raise ImportError(
            "Paths with >2 internal nodes require scipy.optimize.milp. "
            "Install scipy or set lmax <= 3."
        ) from exc

    internal_nodes = sorted(
        {node for r in constrained for node in r["internal_nodes"]},
        key=str,
    )
    node_index = {node: i for i, node in enumerate(internal_nodes)}
    incidence = lil_matrix((len(internal_nodes), len(constrained)), dtype=float)
    for j, record in enumerate(constrained):
        for node in set(record["internal_nodes"]):
            incidence[node_index[node], j] = 1.0

    objective = -np.asarray([r["weight"] for r in constrained], dtype=float)
    result = milp(
        c=objective,
        integrality=np.ones(len(constrained), dtype=int),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(
            incidence.tocsr(),
            lb=-np.inf,
            ub=np.ones(len(internal_nodes), dtype=float),
        ),
        options={"disp": False},
    )
    if not result.success:
        raise RuntimeError(f"Independent-path optimization failed: {result.message}")

    chosen = [
        record
        for record, value in zip(constrained, result.x)
        if value > 0.5
    ]
    selected = [*direct, *chosen]
    strength = float(sum(r["weight"] for r in selected))
    return strength, selected


def calculate_bypassability_metrics(
    path_df: pd.DataFrame,
    *,
    path_col: str = "Path_genes",
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    path_sign_col: str | None = "Path_sign",
    edge_signs_col: str | None = None,
    path_length_col: str | None = None,
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    lmax: int | None = 5,
    candidate_nodes: str | Iterable[str] = "endpoints",
    sign_mode: str = "all",
    return_target_level: bool = False,
    node_universe_df: pd.DataFrame | None = None,
    node_universe_col: str = "Gene_symbol",
):
    """Calculate cascade-aware independent compensatory bypassability.

    For candidate X, downstream targets are active kinase endpoints reachable
    from X in the supplied path table. Before evaluating alternatives, a strict
    active-kinase skeleton is built: an edge connects consecutive active
    kinases along a path, so no skeleton edge can contain another active kinase
    internally.

    After X is deleted in round 0, non-root kinases without a surviving
    predecessor are removed in synchronous rounds until convergence. Each
    X-free candidate path is then truncated to the surviving active kinase
    nearest to target t, deduplicated by the truncated node sequence, and
    reweighted using its truncated length. A truncated path containing any
    other collapsed active kinase is removed. Among the remaining paths, the
    alternative strength is the exact maximum sum of 1/l over paths that share
    no internal node.

    ``sign_mode='all'`` gives the topology-plus-length definition used in the
    primary analysis. ``sign_mode='positive'`` is a polarity-aware sensitivity
    analysis that retains only net activating original and alternative paths.

    Nodes with no downstream active kinase receive NaN, not zero.

    ``node_universe_df`` should be supplied when the full patient-specific
    active-kinase list contains isolated nodes not present as path endpoints.
    Its group columns and ``node_universe_col`` define the active nodes used to
    build each patient's skeleton.
    """
    if sign_mode not in {"all", "positive"}:
        raise ValueError("sign_mode must be 'all' or 'positive'.")

    df = prepare_path_dataframe(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
    )
    if sign_mode == "positive":
        df = df.loc[df["_path_sign"] > 0].copy()

    universe_map = _group_active_node_map(
        node_universe_df,
        group_cols=group_cols,
        node_universe_col=node_universe_col,
    )

    node_records = []
    target_records = []
    # Critical scope rule: every optimization below is rebuilt and solved
    # independently inside one patient (or, more generally, one group_cols
    # combination). Paths and alternative sources never cross groups.
    grouped = df.groupby(list(group_cols), dropna=False, sort=False)

    for group_key, gdf in grouped:
        if not isinstance(group_key, tuple):
            group_key = (group_key,)
        group_info = dict(zip(group_cols, group_key))

        endpoint_nodes = set(gdf[source_col]).union(gdf[target_col])
        active_nodes = universe_map.get(group_key, endpoint_nodes)
        skeleton = _build_active_kinase_skeleton(gdf, active_nodes)

        path_records_by_target = defaultdict(list)
        original_strength = defaultdict(float)
        row_cols = [
            source_col,
            target_col,
            "_path_nodes",
            "_path_length",
            "_path_weight",
        ]
        for source, target, nodes, length, weight in gdf[row_cols].itertuples(
            index=False, name=None
        ):
            record = {
                "source": source,
                "target": target,
                "nodes": tuple(nodes),
                "internal_nodes": frozenset(nodes[1:-1]),
                "active_nodes": frozenset(
                    node for node in nodes if node in active_nodes
                ),
                "length": int(length),
                "weight": float(weight),
            }
            path_records_by_target[target].append(record)
            original_strength[(source, target)] += float(weight)

        if isinstance(candidate_nodes, str):
            if candidate_nodes == "endpoints":
                candidates = active_nodes
            elif candidate_nodes == "all":
                candidates = set()
                for nodes in gdf["_path_nodes"]:
                    candidates.update(nodes)
            else:
                raise ValueError(
                    "candidate_nodes must be 'endpoints', 'all', or an iterable."
                )
        else:
            candidates = set(candidate_nodes)

        downstream_by_source = defaultdict(list)
        for source, target in original_strength:
            downstream_by_source[source].append(target)

        for x in sorted(candidates, key=str):
            support = _deletion_support_from_skeleton(skeleton, x)
            surviving_nodes = support["surviving_nodes"]
            targets = downstream_by_source.get(x, [])
            if not targets:
                node_records.append(
                    {
                        **group_info,
                        "Kinase": x,
                        "bypassability": np.nan,
                        "n_bypass_downstream_targets": 0,
                        "n_targets_with_any_bypass": 0,
                        "n_fully_bypassed_targets": 0,
                        "original_downstream_strength": 0.0,
                        "retained_bypass_strength": 0.0,
                        **_cascade_qc_fields(support),
                    }
                )
                continue

            weighted_numerator = 0.0
            total_original_strength = 0.0
            n_any = 0
            n_full = 0

            for target in targets:
                w_xt = float(original_strength[(x, target)])
                topological_alternatives = [
                    record
                    for record in path_records_by_target[target]
                    if record["source"] not in {x, target}
                    and x not in record["nodes"]
                ]
                alternatives = _truncate_and_deduplicate_bypass_paths(
                    topological_alternatives,
                    target=target,
                    surviving_nodes=surviving_nodes,
                    active_nodes=active_nodes,
                )
                a_ind, selected = _select_max_weight_node_disjoint_paths(
                    alternatives
                )
                b_xt = min(a_ind / w_xt, 1.0) if w_xt > 0 else np.nan
                retained = min(a_ind, w_xt)
                weighted_numerator += retained
                total_original_strength += w_xt
                n_any += int(a_ind > 0)
                n_full += int(b_xt >= 1.0 - 1e-12)

                if return_target_level:
                    target_records.append(
                        {
                            **group_info,
                            "Kinase": x,
                            target_col: target,
                            "original_strength": w_xt,
                            "independent_bypass_strength": a_ind,
                            "target_bypassability": b_xt,
                            "n_topological_alternative_paths": len(
                                topological_alternatives
                            ),
                            "n_alternative_paths": len(alternatives),
                            "topological_alternative_sources": _sorted_nodes(
                                {r["source"] for r in topological_alternatives}
                            ),
                            "supported_alternative_sources": _sorted_nodes(
                                {r["source"] for r in alternatives}
                            ),
                            "n_alternative_sources": len(
                                {r["source"] for r in alternatives}
                            ),
                            "n_selected_independent_paths": len(selected),
                            "n_selected_sources": len(
                                {r["source"] for r in selected}
                            ),
                            "selected_bypass_paths": [
                                ">".join(map(str, r["nodes"])) for r in selected
                            ],
                            "selected_path_lengths": [r["length"] for r in selected],
                            # These are the actual canonical candidates and
                            # optimum used above, for deletion diagnostics.
                            "available_bypass_paths": [
                                {"nodes": list(r["nodes"]), "source": r["source"],
                                 "length": r["length"], "weight": r["weight"],
                                 "internal_nodes": _sorted_nodes(r["internal_nodes"]),
                                 "selected": any(r["nodes"] == s["nodes"] for s in selected)}
                                for r in sorted(alternatives, key=lambda r: (r["length"], tuple(map(str, r["nodes"]))))
                            ],
                        }
                    )

            bypassability = (
                weighted_numerator / total_original_strength
                if total_original_strength > 0
                else np.nan
            )
            node_records.append(
                {
                    **group_info,
                    "Kinase": x,
                    "bypassability": bypassability,
                    "n_bypass_downstream_targets": len(targets),
                    "n_targets_with_any_bypass": n_any,
                    "n_fully_bypassed_targets": n_full,
                    "original_downstream_strength": total_original_strength,
                    "retained_bypass_strength": weighted_numerator,
                    **_cascade_qc_fields(support),
                }
            )

    node_result = pd.DataFrame(node_records)
    if return_target_level:
        return node_result, pd.DataFrame(target_records)
    return node_result


# ---------------------------------------------------------------------
# One-stop wrapper
# ---------------------------------------------------------------------

def calculate_all_network_metrics(
    path_df: pd.DataFrame,
    *,
    path_col: str = "Path_genes",
    source_col: str = "Source_gene",
    target_col: str = "Target_gene",
    path_sign_col: str | None = "Path_sign",
    edge_signs_col: str | None = None,
    path_length_col: str | None = None,
    group_cols: Sequence[str] = ("Cohort", "Patient"),
    lmax: int | None = 5,
    normalization: str = "maxabs",
    candidate_nodes: str | Iterable[str] = "endpoints",
    bypass_sign_mode: str = "all",
    node_universe_df: pd.DataFrame | None = None,
    node_universe_col: str = "Gene_symbol",
    balance_eps: float = 1e-9,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Calculate all metrics and return exactly two tables:
    ``(pair_detail_df, patient_node_df)``.

    pair_detail_df
        One row per (group..., source, target) pair. Contains the full set
        of paths contributing to that pair (nodes, lengths, directions,
        weights, internal nodes) alongside the pair-level PBR metrics
        omega_ij, pi_ij, path_balance, and dominant_direction.

    patient_node_df
        One row per (group..., Kinase). Contains iota/sigma, their
        normalized values, directional_influence_score, bypassability,
        control_score, coverage, dependency, plus upstream/downstream pair
        counts, path counts, and weighted path totals for that kinase.

    If ``node_universe_df`` is supplied, its group columns and
    ``node_universe_col`` define the complete active-kinase universe. Active
    kinases absent from the path table are retained with zero path-based
    metrics and NaN bypassability.
    """
    group_cols = list(group_cols)

    path_details = prepare_path_dataframe(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
    )

    pair_metrics = calculate_pbr_pair_metrics(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
    )

    # ------------------------------------------------------------------
    # pair_detail_df: pair-level metrics + full per-path detail lists.
    # ------------------------------------------------------------------
    pair_keys = [*group_cols, source_col, target_col]

    path_lists = (
        path_details.groupby(pair_keys, dropna=False)
        .agg(
            Paths=(path_col, list),
            Path_nodes=("_path_nodes", list),
            Path_lengths=("Path_length", list),
            Path_directions=("Path_direction", list),
            Path_weights=("Path_weight", list),
            Internal_nodes=("Internal_nodes", list),
        )
        .reset_index()
    )

    pair_detail_df = pair_metrics.merge(path_lists, on=pair_keys, how="left")

    pair_detail_df["path_balance"] = np.where(
        pair_detail_df["omega_ij"] > 0,
        pair_detail_df["pi_ij"] / pair_detail_df["omega_ij"],
        0.0,
    )
    # Backward-compatible alias: this is the same quantity that earlier
    # notebook versions called "normalized_pi" (pi / omega, range [-1, 1]).
    pair_detail_df["normalized_pi"] = pair_detail_df["path_balance"]

    pair_detail_df["dominant_direction"] = np.select(
        [
            pair_detail_df["path_balance"] > balance_eps,
            pair_detail_df["path_balance"] < -balance_eps,
        ],
        ["positive", "negative"],
        default="balanced",
    )

    # ------------------------------------------------------------------
    # patient_node_df: node-level PBR + control metrics + up/downstream
    # pair/path statistics.
    # ------------------------------------------------------------------
    pbr_node_metrics = calculate_pbr_node_metrics(
        pair_metrics,
        source_col=source_col,
        target_col=target_col,
        group_cols=group_cols,
    )

    pbr_node_metrics = calculate_directional_influence_score(
        pbr_node_metrics,
        group_cols=group_cols,
        normalization=normalization,
    )

    control_metrics = calculate_control_metrics(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
        candidate_nodes=candidate_nodes,
    )

    bypassability_metrics = calculate_bypassability_metrics(
        path_df,
        path_col=path_col,
        source_col=source_col,
        target_col=target_col,
        path_sign_col=path_sign_col,
        edge_signs_col=edge_signs_col,
        path_length_col=path_length_col,
        group_cols=group_cols,
        lmax=lmax,
        candidate_nodes=candidate_nodes,
        sign_mode=bypass_sign_mode,
        node_universe_df=node_universe_df,
        node_universe_col=node_universe_col,
    )

    upstream_stats = (
        pair_metrics.groupby([*group_cols, source_col], dropna=False)
        .agg(
            n_upstream_pairs=(target_col, "nunique"),
            n_upstream_paths=("n_paths", "sum"),
            upstream_path_weight=("omega_ij", "sum"),
            upstream_signed_weight=("pi_ij", "sum"),
        )
        .reset_index()
        .rename(columns={source_col: "Kinase"})
    )

    downstream_stats = (
        pair_metrics.groupby([*group_cols, target_col], dropna=False)
        .agg(
            n_downstream_pairs=(source_col, "nunique"),
            n_downstream_paths=("n_paths", "sum"),
            downstream_path_weight=("omega_ij", "sum"),
            downstream_signed_weight=("pi_ij", "sum"),
        )
        .reset_index()
        .rename(columns={target_col: "Kinase"})
    )

    patient_node_df = pbr_node_metrics.merge(
        control_metrics,
        on=[*group_cols, "Kinase"],
        how="outer",
    )
    patient_node_df = patient_node_df.merge(
        bypassability_metrics,
        on=[*group_cols, "Kinase"],
        how="outer",
    )
    patient_node_df = patient_node_df.merge(
        upstream_stats,
        on=[*group_cols, "Kinase"],
        how="outer",
    )
    patient_node_df = patient_node_df.merge(
        downstream_stats,
        on=[*group_cols, "Kinase"],
        how="outer",
    )

    count_cols = [
        "n_upstream_pairs",
        "n_upstream_paths",
        "n_downstream_pairs",
        "n_downstream_paths",
        "n_reachable_pairs",
        "n_controlled_pairs",
        "n_bypass_downstream_targets",
        "n_targets_with_any_bypass",
        "n_fully_bypassed_targets",
        "n_original_root_nodes",
        "n_cascade_rounds",
        "n_final_surviving_nodes",
        "n_collapsed_nodes",
        "intervention_round",
        "cascade_termination_round",
    ]
    float_cols = [
        "iota",
        "sigma",
        "iota_norm",
        "sigma_norm",
        "directional_influence_score",
        "control_score",
        "coverage",
        "dependency",
        "control_polarity",
        "control_from_components",
        "control_decomposition_error",
        "upstream_path_weight",
        "upstream_signed_weight",
        "downstream_path_weight",
        "downstream_signed_weight",
        "original_downstream_strength",
        "retained_bypass_strength",
    ]

    if node_universe_df is not None:
        universe_required = [*group_cols, node_universe_col]
        universe_missing = [
            c for c in universe_required if c not in node_universe_df.columns
        ]
        if universe_missing:
            raise KeyError(
                f"node_universe_df is missing required columns: {universe_missing}"
            )
        universe = node_universe_df.copy().rename(
            columns={node_universe_col: "Kinase"}
        )
        universe = universe.drop_duplicates([*group_cols, "Kinase"])
        metric_overlap = [
            c
            for c in universe.columns
            if c in patient_node_df.columns and c not in [*group_cols, "Kinase"]
        ]
        if metric_overlap:
            universe = universe.drop(columns=metric_overlap)
        patient_node_df = universe.merge(
            patient_node_df,
            on=[*group_cols, "Kinase"],
            how="left",
        )

    count_cols = [c for c in count_cols if c in patient_node_df.columns]
    float_cols = [c for c in float_cols if c in patient_node_df.columns]

    patient_node_df[float_cols] = patient_node_df[float_cols].fillna(0.0)
    patient_node_df[count_cols] = patient_node_df[count_cols].fillna(0).astype(int)

    if "control_dominant_direction" in patient_node_df.columns:
        patient_node_df["control_dominant_direction"] = patient_node_df[
            "control_dominant_direction"
        ].fillna("balanced")

    return pair_detail_df, patient_node_df
