"""CLI-level tests for prep-pheno, summarize, plot, and cv bookkeeping."""
import numpy as np
import pandas as pd
import pytest

from gsacc.cli import main
from gsacc.cv import parse_xrm_args
from gsacc.datasets import load_datasets
from gsacc.common import GsaccError


# ---------------- prep-pheno ----------------

def make_phe_file(tmp_path, name, n=30, seed=0):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({
        "id": [f"H1-{i}" for i in range(1, n + 1)],
        "strain": rng.choice(["S1", "S2", "S3"], n),
        "stage": rng.choice([1, 2, 3], n),
        "age": rng.integers(600, 900, n).astype(float),
        "trait": rng.normal(10, 2, n),
    })
    p = tmp_path / f"{name}.phe"
    df.to_csv(p, sep="\t", index=False)
    return p


def test_prep_pheno_cli(tmp_path):
    phe = make_phe_file(tmp_path, "metA")
    out = tmp_path / "pheno"
    rc = main(["prep-pheno", "--pheno", str(phe),
               "--dcovar", "strain,stage", "--qcovar", "age",
               "--out", str(out)])
    assert rc == 0
    f = out / "metA.txt"
    assert f.exists()
    df = pd.read_csv(f, sep="\t")
    assert list(df.columns) == ["ID", "corrected"]
    assert len(df) == 30
    assert list(df["ID"][:3]) == ["H1-1", "H1-2", "H1-3"]

    # in-memory OLS check: residuals orthogonal to the variance-filtered
    # design matrix (the intercept column, std=0, is dropped — legacy
    # behavior preserved verbatim)
    orig = pd.read_csv(phe, sep="\t")
    from gsacc.prep_pheno import ols_correct
    corr = ols_correct(orig, ["strain", "stage"], ["age"], "trait")
    resid = corr - orig["trait"].values.mean()
    X_cols = []
    for d in ["strain", "stage"]:
        dum = pd.get_dummies(orig[d].astype(str), drop_first=True)
        for c in dum.columns:
            X_cols.append(dum[c].astype(float).values)
    X_cols.append(orig["age"].astype(float).values)
    X = np.column_stack([np.ones(len(orig))] + X_cols)
    keep = [j for j in range(X.shape[1]) if np.std(X[:, j]) > 1e-12]
    assert np.abs(X[:, keep].T @ resid).max() < 1e-8
    # file on disk matches in-memory values up to %.6f rounding
    assert np.abs(df["corrected"].values - corr).max() < 1e-6


def test_prep_pheno_missing_column(tmp_path):
    phe = make_phe_file(tmp_path, "metB")
    rc = main(["prep-pheno", "--pheno", str(phe),
               "--dcovar", "not_a_col", "--out", str(tmp_path / "o")])
    assert rc == 1


# ---------------- cv arg parsing ----------------

def test_parse_xrm(tmp_path):
    grm = tmp_path / "grm"
    grm.mkdir()
    for stem in ("a", "b", "c"):
        (grm / f"{stem}.GRM.GA.bin").write_text("x")
    models = parse_xrm_args(["a", "a,b", "a,b,c"], str(grm))
    assert [lbl for lbl, _ in models] == ["a", "a-b", "a-b-c"]
    assert models[1][1] == [str(grm / "a.GRM.GA"), str(grm / "b.GRM.GA")]


def test_parse_xrm_rejects_dash_in_stem(tmp_path):
    with pytest.raises(GsaccError):
        parse_xrm_args(["bad-stem"], str(tmp_path))


# ---------------- datasets metadata ----------------

def test_load_datasets_defaults(tmp_path):
    tsv = tmp_path / "ds.tsv"
    tsv.write_text("dataset\nonly_name\n")
    meta = load_datasets(str(tsv))
    row = meta.iloc[0]
    assert row["dataset"] == "only_name"
    assert row["label"] == "only_name"
    assert row["color"] and row["marker"] and row["order"] == 1


def test_load_datasets_full(tmp_path):
    tsv = tmp_path / "ds.tsv"
    tsv.write_text(
        "#comment\ndataset\tds_type\tvar_type\tlabel\tcolor\tmarker\torder\n"
        "x1\tX\tSNP\tX SNP\t#123456\to\t2\n"
        "x2\tX\tINDEL\tX INDEL\t\t\t1\n")
    meta = load_datasets(str(tsv))
    assert list(meta["dataset"]) == ["x2", "x1"]  # order column respected
    assert meta.loc[meta.dataset == "x1", "color"].iloc[0] == "#123456"
    # x2 falls back to the same color as x1 (shared ds_type) but its own marker
    assert meta.loc[meta.dataset == "x2", "color"].iloc[0] == "#123456"


# ---------------- summarize + plot ----------------

def make_cv_tree(tmp_path, trait="metA", datasets=("g1", "g2"), n_rep=2, n_fold=5):
    rng = np.random.default_rng(7)
    for ds in datasets:
        d = tmp_path / "cv" / trait / ds
        d.mkdir(parents=True)
        with open(d / "all_correlations.txt", "w") as f:
            f.write("file\tr\n")
            for rep in range(1, n_rep + 1):
                for fold in range(1, n_fold + 1):
                    f.write(f"rep{rep}_fold{fold}\t{rng.uniform(0.2, 0.6):.6f}\n")


def test_summarize_and_plot_cli(tmp_path):
    make_cv_tree(tmp_path)
    meta = tmp_path / "ds.tsv"
    meta.write_text("dataset\tds_type\tvar_type\tlabel\tcolor\tmarker\torder\n"
                    "g1\tG1\tSNP\tG1 SNP\t#52B4CD\to\t1\n"
                    "g2\tG2\tINDEL\tG2 INDEL\t#159C84\ts\t2\n")
    out = tmp_path / "sum"
    rc = main(["summarize", "--cv-dir", str(tmp_path / "cv"),
               "--datasets", str(meta), "--out", str(out)])
    assert rc == 0
    long_df = pd.read_csv(out / "gs_long.tsv", sep="\t")
    assert len(long_df) == 2 * 2 * 5
    assert {"trait", "dataset", "ds_type", "var_type", "r"} <= set(long_df.columns)
    assert (out / "gs_mean_se_table.tsv").exists()

    rc = main(["plot", "--long", str(out / "gs_long.tsv"),
               "--datasets", str(meta), "--out", str(tmp_path / "plots")])
    assert rc == 0
    assert (tmp_path / "plots" / "gs_trait_boxplot.png").exists()
    assert (tmp_path / "plots" / "gs_trait_boxplot.svg").exists()


def test_summarize_legacy_filename(tmp_path):
    """all_50_correlations.txt (legacy scripts) must still be picked up."""
    d = tmp_path / "cv2" / "metX" / "vg_snp"
    d.mkdir(parents=True)
    (d / "all_50_correlations.txt").write_text(
        "file\tr\nrep1_fold1\t0.400000\nrep1_fold2\t0.500000\n")
    out = tmp_path / "sum2"
    rc = main(["summarize", "--cv-dir", str(tmp_path / "cv2"), "--out", str(out)])
    assert rc == 0
    long_df = pd.read_csv(out / "gs_long.tsv", sep="\t")
    assert len(long_df) == 2
    assert long_df["r"].tolist() == [0.4, 0.5]


def test_help_all_subcommands(capsys):
    for sub in ["prep-pheno", "make-grm", "cv", "summarize", "plot"]:
        with pytest.raises(SystemExit) as e:
            main([sub, "--help"])
        assert e.value.code == 0
        out = capsys.readouterr().out
        assert "INPUT" in out or "INPUT:" in out
