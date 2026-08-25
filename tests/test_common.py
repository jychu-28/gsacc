"""Unit tests for the correctness core: folds, pearson, .rand parsing."""
import os
import random

import numpy as np
import pytest

from gsacc.common import (GsaccError, make_folds, parse_rand, pearson,
                          read_corrected_phe, resolve_hiblup)


def test_make_folds_matches_legacy_expression():
    """gsacc make_folds must equal the original scripts element-wise."""
    n, k, seed = 583, 5, 100 + 5
    rng = random.Random(seed)
    legacy = [1, 2, 3, 4, 5] * (n // 5) + list(range(1, n % 5 + 1))
    rng.shuffle(legacy)
    assert make_folds(n, k, seed) == legacy


def test_make_folds_sizes():
    for n, k in [(583, 5), (100, 5), (7, 3), (2, 5)]:
        f = make_folds(n, k, 42)
        assert len(f) == n
        assert set(f) == set(range(1, min(k, n) + 1))


def test_pearson_matches_numpy():
    rng = np.random.default_rng(1)
    x = list(rng.normal(size=50))
    y = list(rng.normal(size=50))
    assert pearson(x, y) == pytest.approx(np.corrcoef(x, y)[0, 1], abs=1e-12)


def test_pearson_edge_cases():
    assert np.isnan(pearson([1.0], [2.0]))          # n < 2
    assert np.isnan(pearson([1.0, 1.0], [1.0, 2.0]))  # zero variance


def test_parse_rand_single_grm():
    path = "/tmp/_gsacc_test_single.rand"
    with open(path, "w") as f:
        f.write("ID\tvg_snp.GRM.GA\tresiduals\n")
        f.write("A\t-0.0288634\t-0.142949\n")
        f.write("B\t-1.00572\t-0.397006\n")
    g = parse_rand(path)
    assert g == {"A": pytest.approx(-0.0288634),
                 "B": pytest.approx(-1.00572)}
    os.remove(path)


def test_parse_rand_multi_grm_sums_all_columns():
    path = "/tmp/_gsacc_test_multi.rand"
    with open(path, "w") as f:
        f.write("ID\tbwa_snp.GRM.GA\tbwa_indel.GRM.GA\tresiduals\n")
        f.write("A\t-0.0752831\t0.25\t-0.111642\n")
        f.write("B\t-0.837861\t-0.0\t-0.579973\n")
    g = parse_rand(path)
    assert g["A"] == pytest.approx(-0.0752831 + 0.25)
    assert g["B"] == pytest.approx(-0.837861)
    os.remove(path)


def test_read_corrected_phe(tmp_path):
    p = tmp_path / "t.txt"
    p.write_text("ID\tcorrected\nH1-1\t11.854268\nH1-10\t-0.5\n")
    ids, obs = read_corrected_phe(str(p))
    assert ids == ["H1-1", "H1-10"]
    assert obs == [11.854268, -0.5]


def test_resolve_hiblup_explicit(tmp_path, monkeypatch):
    exe = tmp_path / "hiblup"
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    monkeypatch.delenv("GSACC_HIBLUP", raising=False)
    monkeypatch.delenv("HIBLUP", raising=False)
    assert resolve_hiblup(str(exe)) == str(exe)
    with pytest.raises(GsaccError):
        resolve_hiblup("/nonexistent/hiblup")
