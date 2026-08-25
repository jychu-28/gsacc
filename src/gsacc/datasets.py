"""Dataset metadata: parsing the optional TSV consumed by summarize and plot."""
import io
import os

import pandas as pd

from .common import GsaccError

REQUIRED_COLS = ["dataset"]
OPTIONAL_COLS = ["ds_type", "var_type", "label", "color", "marker", "order"]

DEFAULT_COLORS = ["#52B4CD", "#159C84", "#DC4F39", "#8C6D31",
                  "#7B68EE", "#66CCEE", "#BB5566", "#FFB000"]
DEFAULT_MARKERS = ["o", "s", "D", "^", "v", "P", "X", "*"]


def load_datasets(path):
    """Load the dataset metadata TSV into a DataFrame.

    Only 'dataset' is required. ds_type+var_type must appear together or not
    at all. Missing color/marker/order are filled from default style cycles
    when the TSV omits them (by first appearance of ds_type / var_type).
    """
    if not os.path.isfile(path):
        raise GsaccError(f"datasets metadata file not found: {path}")
    with open(path) as f:
        lines = f.read().splitlines()
    # drop full-line comments BEFORE the header, but never '#' values inside
    # data rows (colors look like '#52B4CD')
    while lines and lines[0].startswith("#") and "dataset" not in lines[0]:
        lines.pop(0)
    if lines and lines[0].startswith("#"):
        # header itself carries a leading '#' (e.g. '#dataset')
        lines[0] = lines[0].lstrip("#").lstrip()
    lines = [ln for ln in lines if ln.strip()]
    df = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", dtype=str)
    df.columns = [c.strip() for c in df.columns]

    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise GsaccError(
            f"{path}: missing required column(s) {missing}. "
            f"Expected header: dataset\tds_type\tvar_type\tlabel\tcolor\t"
            f"marker\torder (only 'dataset' mandatory)")
    for c in OPTIONAL_COLS:
        if c not in df.columns:
            df[c] = None
    df["dataset"] = df["dataset"].str.strip()

    if df["ds_type"].notna().any() != df["var_type"].notna().any():
        raise GsaccError(
            f"{path}: 'ds_type' and 'var_type' must be provided together")

    seen_c, seen_m = {}, {}
    for i, row in df.iterrows():
        dt = row["ds_type"] if pd.notna(row["ds_type"]) else row["dataset"]
        vt = row["var_type"] if pd.notna(row["var_type"]) else row["dataset"]
        df.at[i, "ds_type"] = dt
        df.at[i, "var_type"] = vt
        if not pd.notna(row["label"]) or not str(row["label"]).strip():
            df.at[i, "label"] = row["dataset"]
        color = row["color"]
        if pd.notna(color) and str(color).strip():
            seen_c.setdefault(dt, str(color).strip())  # explicit wins
        else:
            if dt not in seen_c:
                seen_c[dt] = DEFAULT_COLORS[len(seen_c) % len(DEFAULT_COLORS)]
            df.at[i, "color"] = seen_c[dt]
        marker = row["marker"]
        if pd.notna(marker) and str(marker).strip():
            seen_m.setdefault(vt, str(marker).strip())
        else:
            if vt not in seen_m:
                seen_m[vt] = DEFAULT_MARKERS[len(seen_m) % len(DEFAULT_MARKERS)]
            df.at[i, "marker"] = seen_m[vt]
    df["order"] = pd.to_numeric(df["order"], errors="coerce").fillna(
        pd.Series(range(1, len(df) + 1))).astype(int)
    return df.sort_values("order").reset_index(drop=True)


def attach_meta(long_df, meta_df):
    """Left-join metadata columns onto the long results DataFrame.

    Datasets absent from the metadata keep their name as ds_type/var_type
    and get fallback styling at plot time.
    """
    keep = meta_df[["dataset", "ds_type", "var_type", "label"]]
    out = long_df.merge(keep, on="dataset", how="left")
    out["ds_type"] = out["ds_type"].fillna(out["dataset"])
    out["var_type"] = out["var_type"].fillna(out["dataset"])
    out["label"] = out["label"].fillna(out["dataset"])
    return out
