"""plot: per-trait boxplot + jittered scatter grid of CV accuracies."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .common import GsaccError
from .datasets import DEFAULT_COLORS, DEFAULT_MARKERS, load_datasets


def cmd_plot(args):
    if not os.path.isfile(args.long):
        raise GsaccError(f"long table not found: {args.long}")
    df = pd.read_csv(args.long, sep="\t")
    for col in ("trait", "dataset", "r"):
        if col not in df.columns:
            raise GsaccError(f"{args.long}: missing column '{col}'")

    meta = None
    if args.datasets:
        meta = load_datasets(args.datasets)

    # style maps: explicit metadata wins, otherwise default cycles by
    # first appearance of ds_type / var_type (or dataset if absent)
    has_meta = {"ds_type" in df.columns, "var_type" in df.columns}
    if "ds_type" not in df.columns:
        df["ds_type"] = df["dataset"]
    if "var_type" not in df.columns:
        df["var_type"] = df["dataset"]
    color_of, marker_of = {}, {}
    if meta is not None:
        for _, row in meta.iterrows():
            color_of[row["ds_type"]] = row["color"]
            marker_of[row["var_type"]] = row["marker"]
        order = [d for d in meta["dataset"] if d in df["dataset"].unique()]
        label_of = dict(zip(meta["dataset"], meta["label"]))
    else:
        order = list(dict.fromkeys(df["dataset"]))
        label_of = {d: d for d in order}
    rest = [d for d in dict.fromkeys(df["dataset"]) if d not in order]
    dataset_order = order + rest
    for d in df["dataset"].unique():
        dt = df.loc[df["dataset"] == d, "ds_type"].iloc[0]
        vt = df.loc[df["dataset"] == d, "var_type"].iloc[0]
        color_of.setdefault(dt, DEFAULT_COLORS[len(color_of) % len(DEFAULT_COLORS)])
        marker_of.setdefault(vt, DEFAULT_MARKERS[len(marker_of) % len(DEFAULT_MARKERS)])

    # ---------------- global style (reference-script port) ----------------
    plt.rcParams.update(plt.rcParamsDefault)
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["xtick.direction"] = "in"
    plt.rcParams["ytick.direction"] = "in"
    plt.rcParams["axes.linewidth"] = 0.8
    plt.rcParams["figure.dpi"] = 150
    plt.rcParams["font.family"] = ["DejaVu Sans", "sans-serif"]
    plt.rcParams["figure.facecolor"] = "white"
    plt.rcParams["axes.facecolor"] = "white"

    traits = sorted(df["trait"].unique())
    n_traits = len(traits)
    n_cols = args.ncols
    n_rows = (n_traits + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols,
                             figsize=(3.2 * n_cols, 3.0 * n_rows), dpi=150)
    axes = np.atleast_1d(axes).flatten()
    rng = np.random.default_rng(42)

    for idx, trait in enumerate(traits):
        ax = axes[idx]
        td = df[df["trait"] == trait]
        datasets = [d for d in dataset_order if d in td["dataset"].unique()]
        box_data = [td[td["dataset"] == ds]["r"].values for ds in datasets]

        bp = ax.boxplot(box_data,
                        positions=np.arange(1, len(datasets) + 1),
                        widths=0.6, patch_artist=True,
                        boxprops=dict(facecolor="none", linewidth=1.5),
                        medianprops=dict(linewidth=1.5),
                        whiskerprops=dict(linewidth=1.2, color="#2c3e50"),
                        capprops=dict(linewidth=0),
                        flierprops=dict(marker=""),
                        showfliers=False)

        for i, (box, median) in enumerate(zip(bp["boxes"], bp["medians"])):
            dt = td.loc[td["dataset"] == datasets[i], "ds_type"].iloc[0]
            color = color_of[dt]
            box.set_edgecolor(color)
            median.set_color(color)

        for i, ds in enumerate(datasets):
            sub = td[td["dataset"] == ds]
            dt = sub["ds_type"].iloc[0]
            vt = sub["var_type"].iloc[0]
            x = rng.normal(i + 1, 0.05, size=len(sub))
            ax.scatter(x, sub["r"], s=18, alpha=0.7,
                       color=color_of[dt], marker=marker_of[vt],
                       edgecolor="white", linewidth=0.5, zorder=3)

        ax.set_xlim(0.5, len(datasets) + 0.5)
        ymax = max(1.0, td["r"].max() + 0.05)
        ymin = min(-0.05, td["r"].min() - 0.05)
        ax.set_ylim(ymin, ymax)
        ax.set_xticks(np.arange(1, len(datasets) + 1))
        ax.set_xticklabels([])
        ax.set_title(trait, fontsize=11, weight="bold")
        if idx % n_cols == 0:
            ax.set_ylabel("Correlation (r)", fontsize=10, weight="bold")
        for spine in ax.spines.values():
            spine.set_linewidth(0.8)
            spine.set_color("#2c3e50")

    for i in range(n_traits, len(axes)):
        axes[i].set_visible(False)

    legend_handles = []
    for ds in dataset_order:
        sub = df[df["dataset"] == ds]
        if sub.empty:
            continue
        dt = sub["ds_type"].iloc[0]
        vt = sub["var_type"].iloc[0]
        legend_handles.append(plt.Line2D(
            [0], [0], marker=marker_of[vt], color=color_of[dt],
            linestyle="", markersize=7, markeredgecolor="white",
            markeredgewidth=0.8, label=label_of.get(ds, ds)))

    fig.legend(handles=legend_handles, loc="lower center", ncol=4,
               fontsize=9, frameon=False, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle(args.title, fontsize=15, weight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0.045, 1, 0.97])

    os.makedirs(args.out, exist_ok=True)
    png = os.path.join(args.out, f"{args.name}.png")
    svg = os.path.join(args.out, f"{args.name}.svg")
    fig.savefig(png, dpi=args.dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(svg, format="svg", bbox_inches="tight")
    print(f"Saved: {png}\n      {svg}")
    return 0
