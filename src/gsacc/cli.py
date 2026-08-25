"""gsacc command-line interface: 5 subcommands mirroring the analysis pipeline."""
import argparse
import sys

from . import __version__
from .common import GsaccError


def build_parser():
    p = argparse.ArgumentParser(
        prog="gsacc",
        description="Genomic selection accuracy: K-fold cross-validation "
                    "GBLUP via HIBLUP, with phenotype pre-correction, GRM "
                    "construction, summary tables and plots.\n"
                    "Pipeline: prep-pheno -> make-grm -> cv -> summarize -> plot")
    p.add_argument("--version", action="version",
                   version=f"gsacc {__version__}")
    sub = p.add_subparsers(dest="command", metavar="<command>")
    sub.required = True

    # ---------------- prep-pheno ----------------
    pp = sub.add_parser(
        "prep-pheno",
        help="OLS-correct phenotypes for fixed covariates",
        description=(
            "Pre-correct each trait for fixed covariates by ordinary least "
            "squares and write a 2-column file (ID<TAB>corrected) ready for "
            "'gsacc cv'.\n\n"
            "Model: trait ~ 1 + dummy(discrete covariates, drop_first) + "
            "continuous covariates. Design columns with (near-)zero variance "
            "are dropped. corrected = residual + grand mean.\n\n"
            "INPUT:  one tab-delimited file per trait with a header row, one "
            "row per individual. Required columns: the ID column and the "
            "trait column; plus whatever covariate columns you pass to "
            "--dcovar/--qcovar. Rows with missing values are dropped (count "
            "reported).\n"
            "OUTPUT: <out>/<trait>.txt with header 'ID\\tcorrected', floats "
            "at 6 decimals. Trait name = input filename without extension."),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    src = pp.add_mutually_exclusive_group(required=True)
    src.add_argument("--pheno", nargs="+", metavar="FILE",
                     help="corrected-input phenotype file(s), one per trait")
    src.add_argument("--pheno-dir", metavar="DIR",
                     help="directory of phenotype files (*.phe / *.txt)")
    pp.add_argument("--trait-col", default="trait", metavar="COL",
                    help="trait value column name [default: %(default)s]")
    pp.add_argument("--id-col", default="id", metavar="COL",
                    help="individual ID column name [default: %(default)s]")
    pp.add_argument("--dcovar", action="append", default=[], metavar="COLS",
                    help="discrete (class) covariate column(s), "
                         "comma-separated, repeatable [default: none]")
    pp.add_argument("--qcovar", action="append", default=[], metavar="COLS",
                    help="continuous covariate column(s), comma-separated, "
                         "repeatable [default: none]")
    pp.add_argument("--out", default="gsacc_out/pheno", metavar="DIR",
                    help="output directory [default: %(default)s]")
    pp.set_defaults(func="prep_pheno")

    # ---------------- make-grm ----------------
    mg = sub.add_parser(
        "make-grm",
        help="build genomic relationship matrices (hiblup --make-xrm)",
        description=(
            "Build one additive genomic relationship matrix (GRM) per PLINK "
            "bfile using HIBLUP.\n\n"
            "Runs: hiblup --make-xrm --code-method C --bfile PREFIX "
            "--thread T --step S --out <out-dir>/<name>.GRM\n\n"
            "INPUT:  PLINK binary fileset (PREFIX.bed / .bim / .fam), passed "
            "as '[NAME=]PREFIX' (repeatable). NAME defaults to the basename "
            "of PREFIX and becomes the GRM stem used later by 'gsacc cv "
            "--xrm'.\n"
            "OUTPUT: <out-dir>/<name>.GRM.GA.bin, <name>.GRM.GA.id, "
            "<name>.GRM.log\n\n"
            "Note: HIBLUP must be installed separately. It is located via "
            "--bin, $GSACC_HIBLUP, $HIBLUP or PATH (checked in that order)."),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    mg.add_argument("--bfile", nargs="+", required=True,
                    metavar="[NAME=]PREFIX",
                    help="PLINK bfile prefix, optionally 'NAME=prefix' to "
                         "name the GRM; repeatable")
    mg.add_argument("--bin", default=None, metavar="PATH",
                    help="path to the hiblup binary [default: $GSACC_HIBLUP "
                         "or $HIBLUP or PATH]")
    mg.add_argument("--threads", type=int, default=8, metavar="N",
                    help="threads per GRM build [default: %(default)s]")
    mg.add_argument("--code-method", type=int, default=1, metavar="N",
                    help=" genotype coding method, 1 = VanRaden "
                         "[default: %(default)s]")
    mg.add_argument("--step", type=int, default=10000, metavar="N",
                    help="variants processed per chunk [default: %(default)s]")
    mg.add_argument("--out-dir", default="gsacc_out/grm", metavar="DIR",
                    help="output directory [default: %(default)s]")
    mg.set_defaults(func="make_grm")

    # ---------------- cv ----------------
    cv = sub.add_parser(
        "cv",
        help="K-fold CV GBLUP accuracy (single or multiple random effects)",
        description=(
            "Cross-validated genomic prediction accuracy for every "
            "(trait, GRM-set) cell.\n\n"
            "For each of NREP repetitions: individuals are randomly split "
            "into K folds (seed = SEED-BASE + rep); in each fold the test "
            "individuals' phenotypes are masked to NA and HIBLUP fits "
            "y = mu + g1 + g2 + ... + e, where each random effect gi has its "
            "own genomic relationship matrix (--xrm accepts one or a "
            "comma-separated list of GRM stems = a multi-random-effect "
            "model). GEBV = sum of all random-effect columns in .rand. "
            "Accuracy per fold = Pearson r between GEBV and observed "
            "phenotype over test individuals only.\n\n"
            "INPUT:  2-column phenotype files 'ID\\tcorrected' (output of "
            "prep-pheno), and GRM triplets <grm-dir>/<stem>.GRM.GA.{bin,id} "
            "(output of make-grm).\n"
            "OUTPUT: per cell <out>/<trait>/<xrmset>/ where <xrmset> = GRM "
            "stems joined by '-':\n"
            "  all_correlations.txt  'file<TAB>r', one row per rep x fold\n"
            "  mean_accuracy.txt     key<TAB>value: trait, xrmset, n_rep, "
            "n_fold, n_valid, mean_r, sd, se\n"
            "  pheno_repN_foldK.txt  masked phenotype used per fold\n"
            "  repN/foldK.*          raw HIBLUP outputs (.rand, .beta, ...)\n"
            "  cell.log              every hiblup command line + return code"),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    src = cv.add_mutually_exclusive_group(required=True)
    src.add_argument("--pheno", nargs="+", metavar="FILE",
                     help="2-column phenotype file(s) (ID<TAB>corrected)")
    src.add_argument("--pheno-dir", metavar="DIR",
                     help="directory of 2-column phenotype files (*.txt)")
    cv.add_argument("--trait", nargs="+", metavar="NAME", default=None,
                    help="restrict to these traits [default: all files]")
    cv.add_argument("--grm-dir", required=True, metavar="DIR",
                    help="directory containing <stem>.GRM.GA.{bin,id}")
    cv.add_argument("--xrm", action="append", required=True, metavar="STEMS",
                    help="one GRM set per flag, comma-separated stems; "
                         "repeatable, e.g. --xrm vg_snp --xrm "
                         "vg_snp,vg_indel,vg_sv")
    cv.add_argument("--bin", default=None, metavar="PATH",
                    help="path to the hiblup binary [default: $GSACC_HIBLUP "
                         "or $HIBLUP or PATH]")
    cv.add_argument("--n-rep", type=int, default=10, metavar="N",
                    help="repetitions of the K-fold CV [default: %(default)s]")
    cv.add_argument("--n-fold", type=int, default=5, metavar="K",
                    help="folds per repetition [default: %(default)s]")
    cv.add_argument("--seed-base", type=int, default=100, metavar="N",
                    help="fold seed = seed_base + rep [default: %(default)s]")
    cv.add_argument("--threads", type=int, default=4, metavar="N",
                    help="threads per hiblup fit [default: %(default)s]")
    cv.add_argument("--jobs", type=int, default=1, metavar="N",
                    help="cells to run in parallel (total CPU ~= jobs x "
                         "threads) [default: %(default)s]")
    cv.add_argument("--resume", action="store_true",
                    help="reuse existing repN/foldK.rand, re-fit only "
                         "missing folds")
    cv.add_argument("--force", action="store_true",
                    help="delete existing cell output and rerun everything")
    cv.add_argument("--out", default="gsacc_out/cv", metavar="DIR",
                    help="output directory [default: %(default)s]")
    cv.set_defaults(func="cv")

    # ---------------- summarize ----------------
    sm = sub.add_parser(
        "summarize",
        help="aggregate CV accuracies into summary tables",
        description=(
            "Collect every <cv-dir>/<trait>/<dataset>/all*_correlations.txt "
            "(the wildcard also matches the legacy all_50_correlations.txt) "
            "and produce long, per-cell summary, and wide mean +/- SE "
            "tables.\n\n"
            "INPUT:  one or more cv output directories (--cv-dir, "
            "repeatable); optional dataset metadata TSV (--datasets).\n"
            "OUTPUT: <out>/<prefix>_long.tsv      trait, dataset, ds_type, "
            "var_type, r (one row per rep x fold)\n"
            "        <out>/<prefix>_summary.tsv   mean, median, std, se, "
            "min, max, count, 'mean ± SE', 'mean ± SD'\n"
            "        <out>/<prefix>_mean_se_table.tsv  wide table, traits x "
            "datasets, cells 'mean ± SE'"),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sm.add_argument("--cv-dir", nargs="+", required=True, metavar="DIR",
                    help="cv output directory(ies), repeatable")
    sm.add_argument("--datasets", default=None, metavar="FILE",
                    help="dataset metadata TSV: columns dataset, ds_type, "
                         "var_type, label, color, marker, order (only "
                         "'dataset' mandatory)")
    sm.add_argument("--prefix", default="gs", metavar="STR",
                    help="output filename prefix [default: %(default)s]")
    sm.add_argument("--out", default="gsacc_out/summary", metavar="DIR",
                    help="output directory [default: %(default)s]")
    sm.set_defaults(func="summarize")

    # ---------------- plot ----------------
    pl = sub.add_parser(
        "plot",
        help="per-trait boxplot + scatter grid of accuracies",
        description=(
            "One panel per trait: boxplot of the per-fold correlations per "
            "dataset with jittered scatter points. Color follows ds_type, "
            "marker follows var_type (both from the long table or the "
            "metadata TSV).\n\n"
            "INPUT:  the long table written by 'gsacc summarize' "
            "(--long ..._long.tsv); optional dataset metadata TSV.\n"
            "OUTPUT: <out>/<name>.png (at --dpi) and <out>/<name>.svg"),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    pl.add_argument("--long", required=True, metavar="FILE",
                    help="long results table from 'gsacc summarize'")
    pl.add_argument("--datasets", default=None, metavar="FILE",
                    help="dataset metadata TSV (labels, colors, markers, "
                         "display order)")
    pl.add_argument("--ncols", type=int, default=4, metavar="N",
                    help="panels per row [default: %(default)s]")
    pl.add_argument("--title", default="Genomic prediction accuracy by trait",
                    metavar="TEXT", help="figure title [default: "
                    "%(default)s]")
    pl.add_argument("--name", default="gs_trait_boxplot", metavar="STR",
                    help="output file basename [default: %(default)s]")
    pl.add_argument("--dpi", type=int, default=300, metavar="N",
                    help="PNG resolution [default: %(default)s]")
    pl.add_argument("--out", default="gsacc_out/plots", metavar="DIR",
                    help="output directory [default: %(default)s]")
    pl.set_defaults(func="plot")

    return p


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    # lazy import so --help stays fast and matplotlib loads only when needed
    import gsacc.prep_pheno, gsacc.make_grm, gsacc.cv, gsacc.summarize, gsacc.plot
    dispatch = {
        "prep_pheno": gsacc.prep_pheno.cmd_prep_pheno,
        "make_grm": gsacc.make_grm.cmd_make_grm,
        "cv": gsacc.cv.cmd_cv,
        "summarize": gsacc.summarize.cmd_summarize,
        "plot": gsacc.plot.cmd_plot,
    }
    try:
        return dispatch[args.func](args)
    except GsaccError as e:
        print(f"gsacc: error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
