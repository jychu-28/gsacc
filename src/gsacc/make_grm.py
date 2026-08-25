"""make-grm: build additive genomic relationship matrices via hiblup --make-xrm."""
import os
import subprocess

from .common import GsaccError, resolve_hiblup, run_hiblup


def parse_bfile_spec(spec):
    """Parse '[NAME=]prefix' -> (name, prefix)."""
    if "=" in spec:
        name, prefix = spec.split("=", 1)
        name = name.strip()
        if not name:
            raise GsaccError(f"empty GRM name in --bfile spec: {spec}")
    else:
        name = os.path.basename(spec.rstrip("/"))
    return name, spec


def cmd_make_grm(args):
    hiblup = resolve_hiblup(args.bin)
    os.makedirs(args.out_dir, exist_ok=True)

    for spec in args.bfile:
        name, prefix = parse_bfile_spec(spec)
        for ext in (".bed", ".bim", ".fam"):
            if not os.path.isfile(prefix + ext):
                raise GsaccError(f"bfile missing: {prefix}{ext}")

        outp = os.path.join(args.out_dir, f"{name}.GRM")
        cmd = [hiblup, "--make-xrm",
               "--code-method", str(args.code_method),
               "--bfile", prefix,
               "--thread", str(args.threads),
               "--step", str(args.step),
               "--out", outp]
        print(f"Building GRM '{name}': {' '.join(cmd)}")
        r = run_hiblup(cmd)
        if r.returncode != 0:
            raise GsaccError(
                f"hiblup failed for {name} (rc={r.returncode}):\n"
                f"{(r.stderr or r.stdout)[-2000:]}")

        for ext in (".GA.bin", ".GA.id"):
            if not os.path.isfile(outp + ext):
                raise GsaccError(
                    f"expected output {outp}{ext} was not created")
        print(f"  -> {outp}.GA.bin / .GA.id")

    print(f"DONE: {len(args.bfile)} GRM(s) written to {args.out_dir}")
    return 0
