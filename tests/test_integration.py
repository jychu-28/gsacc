"""End-to-end cv test using a stub hiblup binary (no real HIBLUP needed).

The stub writes a deterministic .rand whose GEBV correlates with the true
phenotype, exercising the full fold/mask/parse/aggregate path.
"""
import os
import stat

import pandas as pd
import pytest

from gsacc.cli import main


STUB = r"""#!/usr/bin/env python3
import sys

# parse --pheno/--out from argv, write .rand with a deterministic GEBV that
# tracks the TRUE phenotype (0.8*y + small index noise) for every
# individual, including masked ones -- like real HIBLUP, prediction for a
# masked individual still comes from GRM information, not from its own y.
pheno = out = None
argv = sys.argv[1:]
for i, a in enumerate(argv):
    if a == "--pheno":
        pheno = argv[i + 1]
    elif a == "--out":
        out = argv[i + 1]
assert pheno and out

ids = []
with open(pheno) as f:
    f.readline()
    for line in f:
        ids.append(line.split()[0])

with open(out + ".rand", "w") as f:
    f.write("ID\tstub.GRM.GA\tresiduals\n")
    for sid in ids:
        i = int(sid.split("-")[1])
        gebv = 0.8 * (i * 0.1) + (i % 7) * 0.01 - 0.03
        f.write(f"{sid}\t{gebv:.6f}\t0\n")
"""


@pytest.fixture
def stub_hiblup(tmp_path):
    exe = tmp_path / "hiblup"
    exe.write_text(STUB)
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    return str(exe)


def test_cv_end_to_end_stub(tmp_path, stub_hiblup):
    # 30 individuals, phenotype = ID index * 0.1 (perfectly predictable)
    phe = tmp_path / "pheno"
    phe.mkdir()
    rows = ["ID\tcorrected"] + [f"H1-{i}\t{i * 0.1:.6f}" for i in range(1, 31)]
    (phe / "metA.txt").write_text("\n".join(rows) + "\n")

    grm = tmp_path / "grm"
    grm.mkdir()
    (grm / "g1.GRM.GA.bin").write_text("x")
    (grm / "g1.GRM.GA.id").write_text("\n".join(f"H1-{i}" for i in range(1, 31)))

    out = tmp_path / "cv"
    rc = main(["cv", "--pheno", str(phe / "metA.txt"),
               "--grm-dir", str(grm), "--xrm", "g1",
               "--bin", stub_hiblup,
               "--n-rep", "2", "--n-fold", "5",
               "--out", str(out)])
    assert rc == 0

    cell = out / "metA" / "g1"
    corr = pd.read_csv(cell / "all_correlations.txt", sep=r"\s+")
    assert len(corr) == 10  # 2 rep x 5 fold
    assert corr["r"].notna().all()
    assert corr["r"].between(0.5, 1.0).all()  # stub GEBV tracks phenotype

    kv = dict(l.split("\t") for l in
              (cell / "mean_accuracy.txt").read_text().splitlines())
    assert kv["trait"] == "metA"
    assert kv["xrmset"] == "g1"
    assert kv["n_valid"] == "10"
    assert (cell / "cell.log").exists()
    # every fold's masked file has exactly n/5 NA rows
    masked = (cell / "pheno_rep1_fold1.txt").read_text().splitlines()
    assert sum(1 for ln in masked if ln.endswith("\tNA")) == 6


def test_cv_multi_grm_stub(tmp_path, stub_hiblup):
    phe = tmp_path / "pheno"
    phe.mkdir()
    # keep the i*0.1 law the stub's GEBV tracks
    rows = ["ID\tcorrected"] + [f"H1-{i}\t{i * 0.1:.6f}" for i in range(1, 26)]
    (phe / "metB.txt").write_text("\n".join(rows) + "\n")

    grm = tmp_path / "grm"
    grm.mkdir()
    for stem in ("a", "b"):
        (grm / f"{stem}.GRM.GA.bin").write_text("x")

    out = tmp_path / "cv"
    rc = main(["cv", "--pheno", str(phe / "metB.txt"),
               "--grm-dir", str(grm), "--xrm", "a,b",
               "--bin", stub_hiblup,
               "--n-rep", "1", "--n-fold", "5",
               "--out", str(out)])
    assert rc == 0
    assert (out / "metB" / "a-b" / "all_correlations.txt").exists()

    # then summarize + plot on the produced tree
    sm = tmp_path / "sum"
    rc = main(["summarize", "--cv-dir", str(out), "--out", str(sm)])
    assert rc == 0
    long_df = pd.read_csv(sm / "gs_long.tsv", sep="\t")
    assert len(long_df) == 5
    rc = main(["plot", "--long", str(sm / "gs_long.tsv"),
               "--out", str(tmp_path / "plots")])
    assert rc == 0
    assert (tmp_path / "plots" / "gs_trait_boxplot.png").exists()
