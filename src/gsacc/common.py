"""Shared helpers: fold construction, Pearson r, .rand parsing, HIBLUP resolution.

The fold and Pearson logic is a verbatim port of the original worker scripts so
that gsacc reproduces their results bit-for-bit.
"""
import math
import os
import random
import shutil
import subprocess


class GsaccError(Exception):
    """User-facing error; cli.main() prints it and exits 1."""


def resolve_hiblup(explicit=None):
    """Locate the hiblup binary: --bin flag > $GSACC_HIBLUP > $HIBLUP > PATH."""
    for cand in (explicit,
                 os.environ.get("GSACC_HIBLUP"),
                 os.environ.get("HIBLUP")):
        if cand:
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return cand
            resolved = shutil.which(cand)
            if resolved:
                return resolved
            raise GsaccError(
                f"hiblup binary not found or not executable: {cand}. "
                "Use --bin, or set $GSACC_HIBLUP, or add hiblup to PATH.")
    found = shutil.which("hiblup")
    if found:
        return found
    raise GsaccError(
        "hiblup not found. Pass --bin /path/to/hiblup, set $GSACC_HIBLUP, "
        "or add hiblup to PATH.")


def make_folds(n, k, seed):
    """Shuffled fold assignment, identical to the original pipeline.

    Original: rng = random.Random(100 + rep)
              folds = [1..K] * (n // K) + [1..n%K]; rng.shuffle(folds)
    """
    r = random.Random(seed)
    folds = list(range(1, k + 1)) * (n // k) + list(range(1, n % k + 1))
    r.shuffle(folds)
    return folds


def pearson(x, y):
    """Pearson correlation; NaN if n < 2 or either side has zero variance."""
    if len(x) < 2:
        return float("nan")
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return float("nan")
    return sxy / math.sqrt(sxx * syy)


def read_corrected_phe(path):
    """Read a 2-column (ID<TAB>corrected) phenotype file -> (ids, values)."""
    ids, obs = [], []
    with open(path) as f:
        f.readline()  # header
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            p = line.split("\t")
            ids.append(p[0])
            obs.append(float(p[1]))
    return ids, obs


def parse_rand(path):
    """Parse a HIBLUP .rand file -> {ID: GEBV}.

    GEBV = sum of ALL random-effect columns (everything except ID and
    residuals). With a single GRM this reduces to column 1; with multiple
    GRMs it sums one GA column per random effect.
    """
    gebv = {}
    with open(path) as f:
        header = f.readline().rstrip("\n").split()
        ga_idx = [i for i, name in enumerate(header)
                  if name != "ID" and name != "residuals"]
        for line in f:
            p = line.split()
            if len(p) >= len(header):
                gebv[p[0]] = sum(float(p[i]) for i in ga_idx)
    return gebv


def run_hiblup(cmd, cwd=None):
    """Run a hiblup command; return the CompletedProcess (caller checks rc)."""
    return subprocess.run(cmd, capture_output=True, text=True, cwd=cwd)


def write_keyval(path, d):
    """Write a key<TAB>value file (mean_accuracy.txt format)."""
    with open(path, "w") as f:
        for k, v in d.items():
            f.write(f"{k}\t{v}\n")
