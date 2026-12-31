"""Run a slide analysis or a single stage. Use check to validate inputs without writing results."""

import argparse
import shutil

from .config import load_config, save_config, work_dir
from .preflight import preflight
from .settings import STAGE_INPUTS, stages_for
from .spatial import export_anndata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sample_stages = ("integrate", "export")
    parser.add_argument("stage", choices=["run", "check", *STAGE_INPUTS])
    parser.add_argument("--config", default="config.yaml", help="Analysis YAML file")
    parser.add_argument("--sample", help="Process one configured slide")
    parser.add_argument("--locus", help="Process one locus and skip joint integration")
    args = parser.parse_args()
    try:
        config = load_config(args.config, stage=args.stage, locus=args.locus)
    except (OSError, TypeError, ValueError) as exc:
        parser.error(f"{args.config} — {exc}")
    if args.sample and args.sample not in config["samples"]:
        parser.error("Choose a sample listed in the configuration")
    if args.locus and (args.locus not in config["loci"] or args.stage in sample_stages):
        parser.error("Choose a configured locus for a per-locus stage")
    cellbin = config["matrix"]["cellbin"]
    if not cellbin and args.stage in ("clone-qc", *sample_stages):
        parser.error("Clone identification requires cellbin matrices")

    samples = [args.sample] if args.sample else config["samples"]
    loci = [args.locus] if args.locus else config["loci"]
    try:
        preflight(config, args.stage, sample=args.sample, locus=args.locus)
    except (OSError, TypeError, ValueError) as exc:
        parser.error(str(exc))
    print(f"Preflight passed for {len(samples)} sample(s), loci {', '.join(loci)}.", flush=True)
    if args.stage == "check":
        return

    from .workflow import (
        generate_matrices,
        integrate_loci,
        preprocess,
        run_barcode_qc,
        run_clone_qc,
    )

    functions = {
        "preprocess": preprocess,
        "barcode-qc": run_barcode_qc,
        "matrix": generate_matrices,
        "clone-qc": run_clone_qc,
    }

    plan = stages_for(config, args.stage, args.locus)
    stages = {key: fn for key, fn in functions.items() if key in plan}
    for sample in samples:
        save_config(config, sample)
        for locus in loci:
            for name, function in stages.items():
                print(f"{sample}  {locus}  {name}", flush=True)
                function(config, sample, locus)
        if "integrate" in plan:
            print(f"{sample}  integrate", flush=True)
            integrate_loci(config, sample)
        if "export" in plan:
            print(f"{sample}  export", flush=True)
            export_anndata(config, sample)
        if args.stage == "run" and not config["output"]["keep_intermediate"]:
            for locus in loci:
                shutil.rmtree(work_dir(config, sample, locus))
