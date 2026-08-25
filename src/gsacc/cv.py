"""cv: K-fold cross-validation GBLUP accuracy, single or multiple GRMs.

Merges the original run_cv_worker.py (single GRM) and
run_cv_worker_multi.py (multi GRM) into one code path. GEBV = sum of all
random-effect columns in .rand, which reduces to column 1 for a single GRM,
so results are bit-identical to both original scripts.
"""
import math
import os
import shutil
from multiprocessing import Pool

from .common import (GsaccError, make_folds, parse_rand, pearson,
                     read_corrected_phe, resolve_hiblup, run_hiblup,
                     write_keyval)


def parse_xrm_args(xrm_values, grm_dir):
    """Parse repeatable --xrm args into [(label, [grm_prefix, ...]), ...].

    Each --xrm occurrence is one model: a comma-separated list of GRM stems
    resolved as <grm-dir>/<stem>.GRM.GA. Label = stems joined with '-'.
    """
    models = []
    for value in xrm_values:
        stems = [s.strip() for s in value.split(",") if s.strip()]
        if not stems:
            raise GsaccError(f"empty --xrm value: {value!r}")
        for s in stems:
            if "-" in s or "," in s:
                raise GsaccError(
                    f"GRM stem must not contain '-' or ',' (label separator): {s}")
        prefixes = [os.path.join(grm_dir, f"{s}.GRM.GA") for s in stems]
        models.append(("-".join(stems), prefixes))
    return models


def run_cell(job):
    """Run one (trait, xrm-set) cell: n_rep x n_fold CV. Top-level for Pool."""
    (trait, label, xrm, pheno_file, out_root,
     n_rep, n_fold, seed_base, threads, hiblup, resume, force) = job

    out = os.path.join(out_root, trait, label)
    if force and os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(out, exist_ok=True)
    xrm_arg = ",".join(xrm)

    ids, obs = read_corrected_phe(pheno_file)
    n = len(ids)

    all_rs = []
    with open(os.path.join(out, "cell.log"), "w") as celllog:
        celllog.write(f"# trait={trait} xrm={xrm_arg} n={n} "
                      f"n_rep={n_rep} n_fold={n_fold} seed_base={seed_base}\n")
        for rep in range(1, n_rep + 1):
            folds = make_folds(n, n_fold, seed_base + rep)
            for fold in range(1, n_fold + 1):
                masked = os.path.join(out, f"pheno_rep{rep}_fold{fold}.txt")
                with open(masked, "w") as g:
                    g.write("ID\tcorrected\n")
                    for i in range(n):
                        v = "NA" if folds[i] == fold else f"{obs[i]:.6f}"
                        g.write(f"{ids[i]}\t{v}\n")

                fout = os.path.join(out, f"rep{rep}", f"fold{fold}")
                os.makedirs(os.path.dirname(fout), exist_ok=True)

                if resume and os.path.isfile(fout + ".rand"):
                    cmd_str = "(resume) skipped, reusing " + fout + ".rand"
                    celllog.write(cmd_str + "\n")
                else:
                    cmd = [hiblup, "--single-trait", "--pheno", masked,
                           "--add", "--xrm", xrm_arg,
                           "--threads", str(threads), "--out", fout]
                    cmd_str = " ".join(cmd)
                    celllog.write(cmd_str + "\n")
                    r = run_hiblup(cmd)
                    if r.returncode != 0 or not os.path.isfile(fout + ".rand"):
                        celllog.write(f"  FAILED rc={r.returncode}\n"
                                      f"{(r.stderr or r.stdout)[-800:]}\n")
                        print(f"[{trait} {label} rep{rep} fold{fold}] "
                              f"HIBLUP FAILED", flush=True)
                        all_rs.append(float("nan"))
                        continue
                    celllog.write("  rc=0\n")

                gebv = parse_rand(fout + ".rand")
                test = [i for i in range(n) if folds[i] == fold]
                x = [gebv[ids[i]] for i in test]
                y = [obs[i] for i in test]
                rr = pearson(x, y)
                all_rs.append(rr)
                print(f"[{trait} {label}] rep{rep} fold{fold} r={rr:.4f}",
                      flush=True)

    valid = [r for r in all_rs if not (isinstance(r, float) and math.isnan(r))]
    mean_r = sum(valid) / len(valid) if valid else float("nan")
    sd_r = ((sum((r - mean_r) ** 2 for r in valid) / len(valid)) ** 0.5
            if len(valid) > 1 else float("nan"))
    se_r = sd_r / math.sqrt(len(valid)) if len(valid) > 1 else float("nan")

    corr_path = os.path.join(out, "all_correlations.txt")
    with open(corr_path, "w") as f:
        f.write("file\tr\n")
        for rep in range(1, n_rep + 1):
            for fold in range(1, n_fold + 1):
                idx = (rep - 1) * n_fold + (fold - 1)
                if idx < len(all_rs):
                    r = all_rs[idx]
                    rs = ("NA" if (isinstance(r, float) and math.isnan(r))
                          else f"{r:.6f}")
                    f.write(f"rep{rep}_fold{fold}\t{rs}\n")

    write_keyval(os.path.join(out, "mean_accuracy.txt"), {
        "trait": trait,
        "xrmset": label,
        "n_rep": n_rep,
        "n_fold": n_fold,
        "n_valid": len(valid),
        "mean_r": f"{mean_r:.6f}",
        "sd": f"{sd_r:.6f}",
        "se": f"{se_r:.6f}",
    })
    print(f"DONE {trait} {label}: mean_r={mean_r:.4f} (n_valid={len(valid)})",
          flush=True)
    return trait, label, mean_r, len(valid)


def cmd_cv(args):
    # resolve phenotype files -> traits
    if args.pheno and args.pheno_dir:
        raise GsaccError("use either --pheno or --pheno-dir, not both")
    if args.pheno:
        files = list(args.pheno)
    elif args.pheno_dir:
        files = sorted(
            os.path.join(args.pheno_dir, f)
            for f in os.listdir(args.pheno_dir)
            if f.endswith(".txt") and not f.startswith("."))
    else:
        raise GsaccError("one of --pheno or --pheno-dir is required")
    for f in files:
        if not os.path.isfile(f):
            raise GsaccError(f"phenotype file not found: {f}")

    by_trait = {}
    for f in files:
        by_trait[os.path.splitext(os.path.basename(f))[0]] = f
    if args.trait:
        missing = [t for t in args.trait if t not in by_trait]
        if missing:
            raise GsaccError(
                f"traits not found among phenotype files: {missing}. "
                f"Available: {sorted(by_trait)}")
        by_trait = {t: by_trait[t] for t in args.trait}

    # resolve xrm models and validate GRMs upfront (fail fast)
    if not args.xrm:
        raise GsaccError("--xrm is required (repeatable; each value is one "
                         "model as a comma-separated list of GRM stems)")
    models = parse_xrm_args(args.xrm, args.grm_dir)
    for label, prefixes in models:
        for p in prefixes:
            if not os.path.isfile(p + ".bin"):
                raise GsaccError(f"GRM not found: {p}.bin")

    hiblup = resolve_hiblup(args.bin)
    os.makedirs(args.out, exist_ok=True)

    jobs = [(trait, label, prefixes, by_trait[trait], args.out,
             args.n_rep, args.n_fold, args.seed_base, args.threads,
             hiblup, args.resume, args.force)
            for trait in sorted(by_trait) for label, prefixes in models]
    print(f"{len(jobs)} cell(s): {len(by_trait)} trait(s) x {len(models)} "
          f"xrm model(s); jobs={args.jobs} threads={args.threads}")

    if args.jobs > 1:
        with Pool(args.jobs) as pool:
            results = pool.map(run_cell, jobs)
    else:
        results = [run_cell(j) for j in jobs]

    n_fail = sum(1 for _, _, m, nv in results
                 if isinstance(m, float) and math.isnan(m))
    if n_fail:
        print(f"WARNING: {n_fail} cell(s) produced no valid folds")
    print(f"DONE: {len(results)} cell(s) written under {args.out}")
    return 0 if n_fail == 0 else 1
