"""prep-pheno: OLS-correct phenotypes for fixed covariates.

Verbatim port of the original prep_correct_phe.py ols_correct(), generalized
to user-specified column names. corrected = residual + grand mean.
"""
import os

import numpy as np
import pandas as pd

from .common import GsaccError


def ols_correct(df, dcovar, qcovar, trait_col):
    """Correct trait for covariates via OLS.

    Design matrix: intercept + get_dummies(discrete, drop_first=True)
    + continuous columns. Columns with std < 1e-12 are dropped.
    Returns corrected = residual + grand mean as np.ndarray.
    """
    y = df[trait_col].astype(float).values
    n = len(y)
    cols = []
    for d in dcovar:
        dum = pd.get_dummies(df[d].astype(str), drop_first=True)
        for c in dum.columns:
            cols.append(dum[c].astype(float).values)
    for c in qcovar:
        cols.append(df[c].astype(float).values)
    X = np.column_stack([np.ones(n)] + cols) if cols else np.ones((n, 1))
    # guard against rank deficiency / constant columns
    keep = [j for j in range(X.shape[1]) if np.std(X[:, j]) > 1e-12]
    X = X[:, keep]
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return resid + y.mean()  # corrected = residual + grand mean


def collect_pheno_files(args):
    """Resolve --pheno / --pheno-dir into a sorted list of files."""
    if args.pheno and args.pheno_dir:
        raise GsaccError("use either --pheno or --pheno-dir, not both")
    if args.pheno:
        files = list(args.pheno)
    elif args.pheno_dir:
        files = sorted(
            os.path.join(args.pheno_dir, f)
            for f in os.listdir(args.pheno_dir)
            if f.endswith((".phe", ".txt")) and not f.startswith("."))
    else:
        raise GsaccError("one of --pheno or --pheno-dir is required")
    for f in files:
        if not os.path.isfile(f):
            raise GsaccError(f"phenotype file not found: {f}")
    return files


def split_col_list(values):
    """Flatten repeatable comma-separated --dcovar/--qcovar args into a list."""
    out = []
    for v in values or []:
        out.extend(x.strip() for x in v.split(",") if x.strip())
    return out


def cmd_prep_pheno(args):
    files = collect_pheno_files(args)
    dcovar = split_col_list(args.dcovar)
    qcovar = split_col_list(args.qcovar)
    os.makedirs(args.out, exist_ok=True)

    for path in files:
        trait = os.path.splitext(os.path.basename(path))[0]
        df = pd.read_csv(path, sep="\t")

        for col in [args.id_col, args.trait_col] + dcovar + qcovar:
            if col not in df.columns:
                raise GsaccError(
                    f"{path}: column '{col}' not found. "
                    f"Available: {list(df.columns)}")

        n0 = len(df)
        needed = [args.id_col, args.trait_col] + dcovar + qcovar
        df = df.dropna(subset=[c for c in needed if c in df.columns])
        if len(df) < n0:
            print(f"{trait}: dropped {n0 - len(df)} rows with missing values "
                  f"({len(df)} remain)")

        corr = ols_correct(df, dcovar, qcovar, args.trait_col)
        out = pd.DataFrame({"ID": df[args.id_col], "corrected": corr})
        outp = os.path.join(args.out, f"{trait}.txt")
        out.to_csv(outp, sep="\t", index=False, float_format="%.6f")
        print(f"{trait}: n={len(df)} corrected -> {outp}")

    print(f"DONE: {len(files)} corrected phenotype file(s) written to {args.out}")
    return 0
