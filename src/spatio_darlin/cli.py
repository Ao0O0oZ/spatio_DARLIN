"""Run a complete slide analysis or a single stage."""

import argparse
import shutil

from .config import load_config, save_config, work_dir
from .spatial import export_anndata
from .workflow import generate_matrices, integrate_loci, preprocess, run_barcode_qc, run_clone_qc

STAGES = {
    "preprocess": preprocess,
    "barcode-qc": run_barcode_qc,
    "matrix": generate_matrices,
    "clone-qc": run_clone_qc,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sample_stages = ("integrate", "export")
    parser.add_argument("stage", choices=["run", *STAGES, *sample_stages])
    parser.add_argument("--config", default="config.yaml", help="Analysis YAML file")
    parser.add_argument("--sample", help="Process one configured slide")
    parser.add_argument("--locus", help="Process one locus and skip joint integration")
    args = parser.parse_args()
    config = load_config(args.config)
    if args.sample and args.sample not in config["samples"]:
        parser.error("Choose a sample listed in the configuration")
    if args.locus and (args.locus not in config["loci"] or args.stage in sample_stages):
        parser.error("Choose a configured locus for a per-locus stage")
    cellbin = config["matrix"]["cellbin"]
    if not cellbin and args.stage in ("clone-qc", *sample_stages):
        parser.error("Clone identification requires cellbin matrices")

    samples = [args.sample] if args.sample else config["samples"]
    loci = [args.locus] if args.locus else config["loci"]
    stages = STAGES.copy()
    if not cellbin:
        del stages["clone-qc"]
    if args.stage in sample_stages:
        stages = {}
    elif args.stage != "run":
        stages = {args.stage: stages[args.stage]}

    full_slide = args.stage == "run" and cellbin and not args.locus
    for sample in samples:
        save_config(config, sample)
        for locus in loci:
            for name, function in stages.items():
                print(f"{sample}  {locus}  {name}", flush=True)
                function(config, sample, locus)
        if full_slide or args.stage == "integrate":
            print(f"{sample}  integrate", flush=True)
            integrate_loci(config, sample)
        if args.stage == "export" or (full_slide and config["output"]["export_anndata"]):
            print(f"{sample}  export", flush=True)
            export_anndata(config, sample)
        if args.stage == "run" and not config["output"]["keep_intermediate"]:
            for locus in loci:
                shutil.rmtree(work_dir(config, sample, locus))
