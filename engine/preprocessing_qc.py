"""Publication-style t-SNE before/after QC, computed from this job's matrices."""
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def embed(expr, label):
    import pandas as pd
    from sklearn.manifold import TSNE
    from sklearn.preprocessing import StandardScaler

    values = StandardScaler().fit_transform(expr.T.fillna(0))
    n = values.shape[0]
    perplexity = 1 if n <= 2 else min(10, n - 1)
    xy = TSNE(n_components=2, perplexity=perplexity, random_state=42,
              init="pca", learning_rate="auto").fit_transform(values)
    frame = pd.DataFrame(xy, columns=["tSNE1", "tSNE2"], index=expr.columns)
    frame["batch"] = label.loc[frame.index].to_numpy()
    return frame


def generate_preprocessing_qc(folder):
    os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".runtime/matplotlib"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    import sklearn
    from threadpoolctl import threadpool_limits
    from engine.paper_style import apply_paper_style, paper_palette, set_paper_style

    folder = Path(folder)
    batch = pd.read_csv(folder / "sample_batch.csv", dtype=str)
    samples = batch["sample"].tolist()
    label = batch.set_index("sample")["batch"].map(lambda b: "User upload" if b == "New upload" else "Reference")
    raw = pd.read_csv(folder / "phos_filtered_raw.csv", index_col=0).loc[:, samples]
    combat = pd.read_csv(folder / "phos_combat.csv", index_col=0).loc[:, samples]
    with threadpool_limits(limits=1):
        before, after = embed(raw, label), embed(combat, label)
    before.to_csv(folder / "tsne_before.csv")
    after.to_csv(folder / "tsne_after.csv")
    order = ["Reference", "User upload"]
    colors = {name: paper_palette[i] for i, name in enumerate(order)}
    with plt.rc_context():
        set_paper_style(font_size=8)
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
        try:
            for ax, frame, title in zip(axes, [before, after], ["Before correction", "After correction"]):
                for name in order:
                    part = frame[frame["batch"] == name]
                    ax.scatter(part["tSNE1"], part["tSNE2"], s=16, alpha=.85, linewidths=0,
                               color=colors[name], label=name)
                apply_paper_style(ax)
                ax.set_title(title)
                ax.set_xlabel("t-SNE 1")
                ax.set_ylabel("t-SNE 2")
            axes[1].legend(frameon=False, loc="best")
            fig.tight_layout()
            for extension in ["png", "pdf", "svg"]:
                fig.savefig(folder / f"preprocessing_qc.{extension}", dpi=200)
        finally:
            plt.close(fig)
    metadata = {"sklearn_version": sklearn.__version__, "random_state": 42, "init": "pca",
                "learning_rate": "auto", "perplexity": 1 if len(samples) <= 2 else min(10, len(samples)-1),
                "standardization": "StandardScaler on expr.T.fillna(0)", "figsize": [7.2, 3.4],
                "groups": label.value_counts().to_dict(),
                "input_sha256": {p: hashlib.sha256((folder / p).read_bytes()).hexdigest()
                                 for p in ["phos_filtered_raw.csv", "phos_combat.csv", "sample_batch.csv"]}}
    (folder / "qc.json").write_text(json.dumps(metadata, indent=2))
    return metadata
