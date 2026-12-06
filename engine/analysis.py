"""Upload validation and report adapters for the original KinaRank calculation scripts."""
import csv
import io
import math
from collections import Counter
from pathlib import Path

import pandas as pd

from engine import patient_network_rerank as original
from engine import kinase_network_metrics as metrics

ROOT = Path(__file__).resolve().parents[1]
REFERENCE_COLUMNS = ["source", "target", "consensus_direction", "consensus_stimulation", "consensus_inhibition"]
STATUS = {
    "high": "High-activity candidates",
    "fallback": "Positive-activity candidates",
    "positive": "Positive-activity candidates",
    "nonpositive": "No candidate targets",
    "missing": "Activity unavailable",
}
NOTES = {
    "fallback": "No kinase exceeded the high-activity threshold (Activity Z > 1.282). Candidates were selected from kinases with Activity Z > 0.",
    "nonpositive": "No kinase had Activity > 0. No candidate targets were generated.",
    "missing": "Activity could not be calculated.",
}
NO_NETWORK = "Network metrics were unavailable for all candidates. The ranking is determined by kinase activity."
MISSING_METRICS = "A dash indicates an unavailable metric. Missing values are handled using the ranking rules."
CANDIDATE_SELECTION_METHOD = (
    "Candidates are selected from Activity Z > 1.282. When a sample has no high-activity kinases, "
    "KinaRank selects from Activity Z > 0 and applies the same network-based ranking."
)


def result_input_type(data=None, input_type=None):
    """Resolve display provenance without renaming persisted engine fields."""
    if input_type in {"activity", "phosphorylation"}:
        return input_type
    data = data or {}
    saved_type = data.get("input_type") or data.get("calculation", {}).get("input_type")
    if saved_type in {"activity", "phosphorylation"}:
        return saved_type
    for report in data.get("reports", {}).values():
        if report.get("input_type") in {"activity", "phosphorylation"}:
            return report["input_type"]
    # Older jobs recorded the actual selection threshold before input_type.
    threshold = data.get("selection_threshold")
    if threshold is not None:
        return "activity" if threshold == 0 else "phosphorylation"
    return "activity"


def activity_label(input_type=None):
    return "Activity Z" if input_type == "phosphorylation" else "Activity"


class InputError(ValueError):
    pass


class ReferenceData:
    def __init__(self):
        self.network_path = original.INTERACTION_PATH
        self.kinome_path = original.KINOME_PATH
        self.genes = original.load_gene_map()
        self.accessions = {symbol: accession for accession, symbol in self.genes.items()}
        interactions = pd.read_parquet(original.INTERACTION_PATH, columns=REFERENCE_COLUMNS)
        self.bridges = original.build_bridge_paths(original.build_core_network(interactions, self.genes))
        self.drugs = self.load_drugs()

    @staticmethod
    def load_drugs():
        data = pd.read_csv(ROOT / "1.data/drug_targets/fda_pki_kinase_target_merged.csv")
        priority = ["ChEMBL", "FDA_MOA", "KinoBeads", "KiRHub"]
        data["Drug"] = data["Drug"].str.strip().str.upper()
        data["Source"] = pd.Categorical(data["Source"], categories=priority, ordered=True)
        data = data.sort_values("Source").drop_duplicates(["Drug", "UniProtID"], keep="first").copy()
        data["Drug"] = data["Drug"].str.upper()
        data = data.loc[data["Source"].isin(priority[:3])]
        annotations = {}
        for drug, accession, source, kd in data[["Drug", "UniProtID", "Source", "Apparent_Kd_or_Residual_activity"]].itertuples(index=False, name=None):
            evidence = "KinoBeads" if source == "KinoBeads" else "MOA"
            annotations.setdefault(accession, []).append({"drug": drug, "evidence": evidence, "source": source,
                                                        "apparent_kd": float(kd) if source == "KinoBeads" and pd.notna(kd) else None})
        for items in annotations.values():
            items.sort(key=lambda item: (item["evidence"] != "MOA", item["drug"]))
        return annotations


def drug_evidence_catalog(rows, annotations, genes, activity=None, activity_threshold=original.ACTIVITY_THRESHOLD):
    """Use the same deduplicated long-table annotations as actionable ranking."""
    activity = activity if activity is not None else {row["accession"]: row.get("activity") for row in rows}
    candidate_ids = {row["accession"] for row in rows}
    used_drugs = {item["drug"] for accession in candidate_ids for item in annotations.get(accession, [])}
    catalog = {drug: [] for drug in sorted(used_drugs)}
    for accession, items in annotations.items():
        for item in items:
            if item["drug"] in catalog:
                score = activity.get(accession)
                score = float(score) if score is not None and math.isfinite(float(score)) else None
                catalog[item["drug"]].append({
                    "accession": accession, "kinase": genes.get(accession, accession),
                    "evidence": item["evidence"], "source": item["source"],
                    "apparent_kd": item.get("apparent_kd"),
                    "activity": score, "high_activity": score is not None and score > activity_threshold,
                    "activity_threshold": activity_threshold,
                })
    for targets in catalog.values():
        targets.sort(key=lambda target: (target["activity"] is None, -(target["activity"] or 0), target["kinase"]))
    return catalog


def duplicated(values):
    return [value for value, count in Counter(values).items() if count > 1]


def read_activity(raw, filename, reference):
    extension = Path(filename).suffix.lower()
    if extension not in {".csv", ".tsv"}:
        raise InputError("Upload a .csv or .tsv activity matrix.")
    try:
        reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""),
                            delimiter="\t" if extension == ".tsv" else ",", strict=True)
        header = next(reader, [])
        patients = header[1:]
        if not patients or any(not patient.strip() for patient in patients):
            raise InputError("The header must contain at least one nonempty sample ID after the accession column.")
        repeated = duplicated(patients)
        if repeated:
            raise InputError("Duplicate sample IDs: " + ", ".join(repeated))
        accessions, matrix, skipped = [], [], []
        for line, row in enumerate(reader, 2):
            if not row or all(not field.strip() for field in row):
                continue
            if len(row) != len(header):
                raise InputError(f"Record {line} has {len(row)} columns. Expected {len(header)}.")
            accession = row[0].strip()
            if not accession:
                raise InputError(f"Record {line} is missing a UniProt accession.")
            accessions.append(accession)
            if accession not in reference.genes:
                skipped.append(accession)
                continue
            matrix.append((accession, row[1:], line))
    except (UnicodeDecodeError, csv.Error) as error:
        raise InputError("Read the input as UTF-8 CSV or TSV: " + str(error)) from error

    repeated = duplicated(accessions)
    if repeated:
        raise InputError("Duplicate UniProt accessions. Correct the matrix and upload it again: " + ", ".join(repeated))
    if not matrix:
        raise InputError("The matrix contains no accessions found in the human kinome reference.")
    values = []
    for accession, entries, line in matrix:
        numeric = []
        for patient, entry in zip(patients, entries):
            token = entry.strip()
            if token.upper() in {"", "NA"}:
                numeric.append(float("nan"))
                continue
            try:
                value = float(token)
            except ValueError:
                raise InputError(f"Record {line}, sample {patient}: expected a numeric Activity value, an empty cell, or NA.") from None
            if not math.isfinite(value):
                raise InputError(f"Record {line}, sample {patient}: the Activity value must be finite.")
            numeric.append(value)
        values.append(numeric)
    activity = pd.DataFrame(
        values,
        index=pd.Index([r[0] for r in matrix], name="UniProtID"),
        columns=patients,
    )

    if not activity.notna().any().any():
        raise InputError(
            "The activity matrix contains no valid numeric activity values. "
            "Provide at least one non-missing value for a recognized kinase."
        )

    return activity, skipped


def json_records(frame):
    return frame.astype(object).where(frame.notna(), None).to_dict(orient="records")


def top_display(values, reference):
    return [
        {"kinase": reference.genes[accession], "accession": accession, "activity": float(score)}
        for accession, score in values.dropna().nlargest(original.TOP_N, keep="all").items()
    ]


def rank_rows(frame, reference):
    data = frame.copy()
    data["final_rank"] = data["score_A_D_B"].rank(ascending=False, method="min").astype(int)
    data["accession"] = data["kinase"].map(reference.accessions)
    actionable = data["accession"].isin(reference.drugs)
    data["actionable_rank"] = data.loc[actionable, "score_A_D_B"].rank(ascending=False, method="min").astype("Int64")
    rows = json_records(data.sort_values(["final_rank", "activity", "kinase"], ascending=[True, False, True]))
    for row in rows:
        row["drugs"] = reference.drugs.get(row["accession"], [])
        row["bypassability_imputed"] = (row["directional_influence_score"] is not None
                                        and row["iota"] == 0 and row["bypassability"] is None)
        row["bypassability_display"] = 0.0 if row["bypassability_imputed"] else row["bypassability"]
    return rows


def run_analysis(activity, reference, *, activity_threshold=None):
    threshold = original.ACTIVITY_THRESHOLD if activity_threshold is None else activity_threshold
    positive_only = threshold == 0
    high = activity.gt(threshold).sum()
    positive = activity.gt(0).any()
    kinds = {p: (("positive" if positive_only else "high") if high[p] else "fallback" if positive[p] else
                 "nonpositive" if activity[p].notna().any() else "missing") for p in activity}
    summaries = [{"index": i, "id": p, "kind": kinds[p], "status": STATUS[kinds[p]],
                  "high_count": None if kinds[p] == "missing" else int(high[p]), "candidate_count": 0}
                 for i, p in enumerate(activity)]
    reports = {}
    selections = [("positive", 0.)] if positive_only else [("high", threshold), ("fallback", 0.)]
    for kind, selection_threshold in selections:
        patients = [p for p in activity if kinds[p] == kind]
        if not patients:
            continue
        selected = original.select_active_kinases(activity[patients], reference.genes, cohort="input", threshold=selection_threshold)
        paths = original.build_patient_path_table(selected, reference.bridges, reference.genes)
        nodes = original.calculate_node_metrics(paths)
        rankings = original.rerank_fixed_weights(selected, nodes)
        for patient, frame in rankings.groupby("cell", sort=False):
            rows = rank_rows(frame, reference)
            frame_paths = paths.loc[paths["Patient"].eq(patient)]
            evidence_paths = [
                {"source": source, "target": target, "path": path.split(">"), "length": length,
                 "sign": sign, "edge_signs": [int(edge) for edge in edge_signs.split(";")], "shortest": shortest}
                for source, target, path, length, sign, edge_signs, shortest in
                frame_paths[["Source_gene","Target_gene","Path_genes","Distance","Path_sign","Edge_signs","Is_shortest"]]
                .sort_values(["Source_gene", "Target_gene", "Distance", "Path_genes"]).itertuples(index=False, name=None)
            ]
            reports[patient] = {
                "id": patient, "kind": kind, "note": NOTES.get(kind), "rows": rows, "paths": evidence_paths,
                "selection_threshold": threshold,
                "no_network": all(r["directional_influence_score"] is None and r["bypassability"] is None for r in rows),
            }
    for summary in summaries:
        patient, kind = summary["id"], summary["kind"]
        if kind == "nonpositive":
            label = activity_label("activity" if positive_only else "phosphorylation")
            reports[patient] = {"id": patient, "kind": kind,
                                "note": f"No kinase had {label} > 0. No candidate targets were generated.",
                                "selection_threshold": threshold,
                                "top": top_display(activity[patient], reference)}
        elif patient in reports:
            summary["candidate_count"] = len(reports[patient]["rows"])
    for report in reports.values():
        save_bypass_diagnostics(report)
    return {"patients": summaries, "reports": reports, "selection_threshold": threshold}


def report_path_frame(report):
    return pd.DataFrame(
        [{"Cohort": "input", "Patient": report["id"], "Source_gene": path["source"],
          "Target_gene": path["target"], "Path_genes": ">".join(path["path"]), "Path_sign": path["sign"]}
         for path in report.get("paths", [])],
        columns=["Cohort", "Patient", "Source_gene", "Target_gene", "Path_genes", "Path_sign"],
    )


def _bypass_universe(report):
    return pd.DataFrame(
        [{"Cohort": "input", "Patient": report["id"], "Gene_symbol": row["kinase"]}
         for row in report.get("rows", [])],
        columns=["Cohort", "Patient", "Gene_symbol"],
    )


def bypass_skeleton(report):
    """Use the calculation engine's strict, sign-independent skeleton.

    Isolated candidates are retained as original roots. Their presence does
    not change the cascade or bypass scores of path-connected candidates.
    """
    saved = report.get("bypass_analysis", {})
    if saved.get("version") == 2:
        return saved["skeleton"]
    names = [row["kinase"] for row in report.get("rows", [])]
    if not names:
        return None
    edges, roots = [], sorted(names)
    if report.get("paths"):
        diagnostic = metrics.calculate_deletion_support_metrics(
            report_path_frame(report), lmax=3, candidate_nodes=names[:1],
            node_universe_df=_bypass_universe(report),
        )
        if not diagnostic.empty:
            record = json_records(diagnostic)[0]
            edges, roots = record["skeleton_edges"], record["original_root_nodes"]
    predecessors = {name: [] for name in names}
    for source, target in edges:
        predecessors[target].append(source)
    return {"nodes": names, "edges": [list(edge) for edge in edges],
            "original_root_nodes": roots, "predecessors": predecessors,
            "path_count": len(report.get("paths", []))}


def _add_target_explanations(report, result):
    """Project actual original/selected paths onto existing strict edges only."""
    active = set(result["skeleton"]["nodes"])
    strict = set(map(tuple, result["skeleton"]["edges"]))
    for target in result["targets"]:
        originals = []
        for path in report.get("paths", []):
            if path["source"] == result["kinase"] and path["target"] == target["Target_gene"]:
                originals.append({"nodes": path["path"], "length": path["length"],
                                  "weight": 1 / path["length"]})
        relations, relevant = set(), {result["kinase"], target["Target_gene"]}
        for path in [*originals, *(p for p in target["available_bypass_paths"] if p["selected"])]:
            chain = [n for n in path["nodes"] if n in active]
            edges = set(zip(chain, chain[1:]))
            if not edges <= strict:
                raise ValueError("Target explanation contains a non-skeleton relation")
            path["skeleton_edges"] = [list(e) for e in sorted(edges)]
            relations.update(edges)
            relevant.update(chain)
        target["original_support_paths"] = originals
        target["explanation_view"] = {"nodes": sorted(relevant), "edges": [list(e) for e in sorted(relations)]}
    return _deletion_overview(result)


def _deletion_overview(result):
    """Show original targets and their eligible surviving alternative support only.

    Full cascade records remain available for calculations, but cascade membership
    by itself does not qualify a node for the deletion overview.
    """
    active = set(result["skeleton"]["nodes"])
    surviving = set(result["cascade"]["final_surviving_nodes"])
    targets = {target["Target_gene"] for target in result["targets"]}
    support, original_edges = set(), set()
    for target in result["targets"]:
        for path in target["original_support_paths"]:
            original_edges.update(map(tuple, path["skeleton_edges"]))
        for path in target["available_bypass_paths"]:
            chain = [name for name in path["nodes"] if name in active]
            if set(chain) <= surviving:
                support.update(chain)
    relevant = {result["kinase"], *targets} | support
    strict = set(map(tuple, result["skeleton"]["edges"]))
    result["local_view"] = {
        "nodes": [name for name in result["skeleton"]["nodes"] if name in relevant],
        "edges": [list(edge) for edge in sorted(strict) if set(edge) <= relevant],
        "original_downstream_targets": sorted(targets),
        "alternative_support_nodes": sorted(support - targets - {result["kinase"]}),
        "original_support_edges": [list(edge) for edge in sorted(original_edges & strict) if set(edge) <= relevant],
    }
    return result


def _assemble_bypass_result(report, node, target_rows, skeleton, source):
    kinase = node["Kinase"]
    row = next(r for r in report["rows"] if r["kinase"] == kinase)
    strict_edges = {tuple(edge) for edge in skeleton["edges"]}
    active = set(skeleton["nodes"])
    selected_edges = set()
    for target in target_rows:
        value = target["target_bypassability"]
        target["support_status"] = "full" if value >= 1 - 1e-12 else "partial" if value > 0 else "none"
        target["deletion_round"] = node["deletion_round_by_node"].get(target["Target_gene"])
        for path in target["available_bypass_paths"]:
            chain = [n for n in path["nodes"] if n in active]
            relations = set(zip(chain, chain[1:]))
            if not relations <= strict_edges:
                raise ValueError("An alternative path refers to a non-skeleton edge")
            path["skeleton_edges"] = [list(edge) for edge in sorted(relations)]
            if path["selected"]:
                selected_edges.update(relations)
    raw, saved = node["bypassability"], row.get("bypassability")
    result = {"kinase": kinase, "raw_bypassability": raw, "saved_raw_bypassability": saved,
            "matches_saved": raw == saved if raw is None or saved is None else math.isclose(raw, saved, abs_tol=1e-9),
            "cascade": node, "skeleton": skeleton,
            "targets": sorted(target_rows, key=lambda t: (t["target_bypassability"], t["Target_gene"])),
            "selected_skeleton_edges": [list(edge) for edge in sorted(selected_edges)],
            "provenance": {"source": source, "patient": report["id"]},
            "sign_mode": "all", "max_path_length": 3}
    return _add_target_explanations(report, result)


def _calculate_bypass_results(report, candidates, source):
    skeleton = bypass_skeleton(report)
    if report.get("paths"):
        nodes, targets = metrics.calculate_bypassability_metrics(
            report_path_frame(report), lmax=3, candidate_nodes=candidates, sign_mode="all",
            return_target_level=True, node_universe_df=_bypass_universe(report))
        node_records = json_records(nodes)
        target_records = json_records(targets) if not targets.empty else []
    else:
        node_records, target_records = [], []
        for name in candidates:
            support = metrics._deletion_support_from_skeleton({n: set() for n in skeleton["nodes"]}, name)
            node_records.append({"Kinase": name, "bypassability": None,
                                 "original_downstream_strength": 0.0, "retained_bypass_strength": 0.0,
                                 **metrics._cascade_qc_fields(support)})
    return {node["Kinase"]: _assemble_bypass_result(
        report, node, [target for target in target_records if target["Kinase"] == node["Kinase"]], skeleton, source)
        for node in node_records}


def save_bypass_diagnostics(report):
    """Calculate once per sample/job and persist the real engine intermediates."""
    names = [row["kinase"] for row in report.get("rows", [])]
    if not names:
        return
    skeleton = bypass_skeleton(report)
    results = _calculate_bypass_results(report, names, "job-calculation")
    if not all(value["matches_saved"] for value in results.values()):
        raise ValueError("Deletion diagnostics disagree with the freshly computed raw bypassability")
    report["bypass_analysis"] = {"version": 2, "skeleton": skeleton, "deletions": results}


def bypass_simulation(report, kinase):
    """Serve this job's saved diagnostics; legacy jobs use their own saved paths."""
    if not any(row["kinase"] == kinase for row in report.get("rows", [])):
        return None
    saved = report.get("bypass_analysis", {})
    if saved.get("version") == 2:
        result = saved["deletions"].get(kinase)
        return _add_target_explanations(report, result) if result else None
    return _calculate_bypass_results(report, [kinase], "recomputed-from-this-job-paths")[kinase]


def pairwise_influence(report):
    if not report.get("paths"):
        return []
    pairs = metrics.calculate_pbr_pair_metrics(report_path_frame(report), lmax=3)
    pairs["normalized_pi"] = pairs["pi_ij"] / pairs["omega_ij"]
    records = json_records(pairs)
    paths_by_pair = {}
    for path in report["paths"]:
        length = len(path["path"]) - 1
        if not 1 <= length <= 3:
            continue
        # PBR retains paths through other active candidates, unlike the
        # collapsed skeleton used by the bypassability calculation.
        paths_by_pair.setdefault((path["source"], path["target"]), []).append(
            {**path, "length": length, "weight": 1 / length}
        )
    for pair in records:
        pair["paths"] = sorted(paths_by_pair[(pair["Source_gene"], pair["Target_gene"])],
                               key=lambda path: (path["length"], -path["weight"],
                                                 path["path"], path["edge_signs"]))
    return records


def bypass_evidence(report, kinase):
    rows = report.get("rows", [])
    row = next((item for item in rows if item["kinase"] == kinase), None)
    if row is None or row["bypassability"] is None:
        return None
    return bypass_simulation(report, kinase)["targets"]


def path_level_rows(report, accessions=None):
    """Export every saved path, independent of pair selection or the five-row preview."""
    accessions = accessions or {}
    active = {row["kinase"] for row in report.get("rows", [])}
    rows = [["Sample ID", "Source kinase", "Source UniProt ID", "Target kinase", "Target UniProt ID",
                     "Path", "Path (UniProt IDs)", "Path length", "Path weight", "Edge signs", "Path sign",
                     "Signed path weight", "Is shortest", "Intermediate candidate kinases"]]
    for path in report.get("paths", []):
        nodes = path["path"]
        length = len(nodes) - 1
        weight = 1 / length
        rows.append([report["id"], path["source"], accessions.get(path["source"], ""),
                         path["target"], accessions.get(path["target"], ""), ">".join(nodes),
                         ">".join(accessions[node] for node in nodes) if all(node in accessions for node in nodes) else "",
                         length, weight, ";".join(map(str, path["edge_signs"])), path["sign"],
                         path["sign"] * weight, path.get("shortest"),
                         ";".join(node for node in nodes[1:-1] if node in active)])
    return rows


def target_prioritization_rows(report, input_type=None):
    """Export the prioritization table with typed metrics and separate evidence columns."""
    label = activity_label(result_input_type(report, input_type))
    rows = [["Sample ID", "Kinase", "UniProt ID", "Final rank", "Actionable rank", label,
             "A", "DIS", "D", "Bypassability", "B", "Final score", "MOA", "KinoBeads"]]
    for row in report.get("rows", []):
        drugs = row.get("drugs", [])
        moa = {d["drug"] for d in drugs if d.get("evidence") == "MOA"}
        beads = {d["drug"] for d in drugs if d.get("evidence") == "KinoBeads"} - moa
        rows.append([report["id"], row["kinase"], row.get("accession"), row.get("final_rank"),
                     row.get("actionable_rank"), row.get("activity"), row.get("A"),
                     row.get("directional_influence_score"), row.get("D"), row.get("bypassability_display"),
                     row.get("B"), row.get("score_A_D_B"), "; ".join(sorted(moa)), "; ".join(sorted(beads))])
    return rows


def network_metrics_rows(report):
    """Export all candidates with full-precision metrics; unavailable metrics stay blank."""
    rows = [["Sample ID", "Kinase", "UniProt ID", "Node influence (iota)", "Node susceptibility (sigma)",
                     "DIS", "DIS percentile (%)", "Bypassability", "Non-bypassability percentile (%)",
                     "Raw bypassability", "Normalized node influence", "Normalized node susceptibility"]]
    for row in report.get("rows", []):
        available = any(row.get(key) is not None for key in ("iota", "sigma", "directional_influence_score"))
        rows.append([report["id"], row["kinase"], row["accession"], row.get("iota"), row.get("sigma"),
                         row.get("directional_influence_score"),
                         row["D"] * 100 if available and row.get("D") is not None else None,
                         row.get("bypassability_display"),
                         row["B"] * 100 if available and row.get("B") is not None else None,
                         row.get("bypassability"), row.get("iota_norm"), row.get("sigma_norm")])
    return rows


def path_level_csv(report, accessions=None):
    out = io.StringIO(newline="")
    csv.writer(out).writerows(path_level_rows(report, accessions))
    return out.getvalue()


def network_metrics_csv(report):
    out = io.StringIO(newline="")
    csv.writer(out).writerows(network_metrics_rows(report))
    return out.getvalue()


def ranking_rows(result, input_type=None):
    label = activity_label(result_input_type(result, input_type))
    columns = ["Sample ID", "Candidate set", "Final rank", "Actionable rank", "Kinase", "UniProt ID",
               "Final score", label, "DIS", "Bypassability", "Activity percentile (A)",
               "DIS percentile (D)", "Non-bypassability percentile (B)", "FDA-approved PKIs and evidence",
               "Node path influence (iota)", "Node path susceptibility (sigma)"]
    rows = [columns]
    for patient in result["patients"]:
        report = result["reports"].get(patient["id"], {})
        for r in report.get("rows", []):
            drugs = r["drugs"]
            rows.append([
                patient["id"], "positive" if patient["kind"] == "fallback" else patient["kind"],
                r["final_rank"], r["actionable_rank"], r["kinase"], r["accession"],
                r["score_A_D_B"], r["activity"], r["directional_influence_score"],
                r["bypassability_display"], r["A"], r["D"], r["B"],
                "; ".join(f'{d["drug"]} ({d["evidence"]})' for d in drugs),
                r["iota"], r["sigma"],
            ])
    return rows


def ranking_csv(result, input_type=None):
    out = io.StringIO(newline="")
    csv.writer(out).writerows(ranking_rows(result, input_type))
    return out.getvalue()


def metadata_csv(result, input_type=None):
    out = io.StringIO(newline="")
    writer = csv.writer(out)
    positive_only = result_input_type(result, input_type) == "activity"
    writer.writerow(["Sample ID", "Result status", "Positive-activity kinases" if positive_only else "High-activity kinases", "Candidate targets", "Report"])
    for patient in result["patients"]:
        writer.writerow([patient["id"], patient["status"],
                         patient["high_count"] if patient["high_count"] is not None else "—",
                         patient["candidate_count"],
                         "View report" if patient["id"] in result["reports"] else "—"])
    return out.getvalue()
