"""summarize: aggregate CV accuracies into long / summary / wide tables."""
import glob
import os

import numpy as np
import pandas as pd

from .common import GsaccError
from .datasets import attach_meta, load_datasets


def collect_long(cv_dirs):
    """Glob <cv-dir>/<trait>/<dataset>/all*_correlations.txt files.

    The wildcard also matches the legacy filename all_50_correlations.txt, so
    results produced by the original ad-hoc scripts summarize unchanged.
    Returns a long DataFrame (trait, dataset, r).
    """
    rows = []
    seen = {}
    for cv_dir in cv_dirs:
        pattern = os.path.join(cv_dir, "*", "*", "all*_correlations.txt")
        for f in sorted(glob.glob(pattern)):
            dataset = os.path.basename(os.path.dirname(f))
            trait = os.path.basename(os.path.dirname(os.path.dirname(f)))
            key = (trait, dataset)
            if key in seen:
                print(f"WARNING: duplicate (trait={trait}, dataset={dataset}) "
                      f"in {f}; already seen in {seen[key]} -- skipping")
                continue
            seen[key] = f
            df = pd.read_csv(f, sep=r"\s+", skiprows=1,
                             names=["file", "r"], dtype={"r": float})
            for r in df["r"].dropna():
                rows.append({"trait": trait, "dataset": dataset, "r": r})
    if not rows:
        raise GsaccError(
            f"no all*_correlations.txt found under: {cv_dirs}. "
            "Run 'gsacc cv' first (layout: <cv-dir>/<trait>/<dataset>/).")
    return pd.DataFrame(rows)


def cmd_summarize(args):
    long_df = collect_long(args.cv_dir)
    meta = None
    if args.datasets:
        meta = load_datasets(args.datasets)
        long_df = attach_meta(long_df, meta)
    else:
        long_df["ds_type"] = long_df["dataset"]
        long_df["var_type"] = long_df["dataset"]
        long_df["label"] = long_df["dataset"]

    os.makedirs(args.out, exist_ok=True)
    long_path = os.path.join(args.out, f"{args.prefix}_long.tsv")
    long_df.to_csv(long_path, sep="\t", index=False)

    summary = (long_df.groupby(["trait", "dataset", "ds_type", "var_type",
                                "label"])["r"]
               .agg(mean="mean", median="median", std="std",
                    min="min", max="max", count="count")
               .reset_index())
    summary["se"] = summary["std"] / np.sqrt(summary["count"])
    summary["mean_se"] = summary.apply(
        lambda x: f"{x['mean']:.3f} ± {x['se']:.3f}", axis=1)
    summary["mean_sd"] = summary.apply(
        lambda x: f"{x['mean']:.3f} ± {x['std']:.3f}", axis=1)
    sum_path = os.path.join(args.out, f"{args.prefix}_summary.tsv")
    summary.to_csv(sum_path, sep="\t", index=False)

    # wide mean±SE table; column order follows metadata 'order' when given
    wide = summary.pivot(index="trait", columns="label", values="mean_se")
    if meta is not None:
        order = [l for l in meta["label"] if l in wide.columns]
        rest = [c for c in wide.columns if c not in order]
        wide = wide[order + rest]
    wide_path = os.path.join(args.out, f"{args.prefix}_mean_se_table.tsv")
    wide.to_csv(wide_path, sep="\t")

    n_traits = long_df["trait"].nunique()
    n_ds = long_df["dataset"].nunique()
    print(f"Traits: {n_traits}, datasets: {n_ds}, "
          f"total r values: {len(long_df)}")
    print(f"Saved: {long_path}\n      {sum_path}\n      {wide_path}")
    return 0
