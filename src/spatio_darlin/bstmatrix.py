# Historical BSTMatrix interface, disabled. The workflow uses the Rust extension.
# """Call the S3000 tools in the active environment."""

# import os
# import subprocess

# from .config import log_path, work_dir
# from .slide import slide_file


# def run_bstmatrix(config, sample, locus, steps):
#     """Translate analysis settings into the tab-delimited BSTMatrix format."""
#     paths = config["paths"]
#     params = config["bstmatrix"]
#     work = work_dir(config, sample, locus)
#     output = work / "bstmatrix"
#     output.mkdir(parents=True, exist_ok=True)
#     settings = {
#         "FQ1": work / "cutadapt/R1.fastq.gz",
#         "FQ2": work / "cutadapt/R2.fastq.gz",
#         "INSIDE": int(params["detect_internal_background"]),
#         "GRAY": params["grayscale_threshold"],
#         "CellSplit": False,
#         "fluorescence": paths["images"] / f"{sample}-FL.tif",
#         "fluorescence_channl": params["fluorescence_channel"],
#         "FLGRAY": params["fluorescence_threshold"],
#         "FEATURE": output / "02.Umi2Gene/features.tsv",
#         "OUTDIR": output,
#         "PREFIX": "out",
#         "LANG": "EN",
#         "BCType": params["barcode_type"],
#         "BCThreads": params["threads"],
#     }
#     if steps != "1":
#         settings["FLU"] = slide_file(config, sample, "HE.txt")
#         settings["HE"] = slide_file(config, sample, "HE.tif")

#     # The vendor's Perl scripts interpolate paths into shell commands.
#     for path in (paths["bstmatrix"], work, paths["images"]):
#         if any(char not in "/._-" and not char.isalnum() for char in str(path)):
#             raise ValueError(f"BSTMatrix needs a shell-safe path without spaces: {path}")
#     filename = work / "bstmatrix.txt"
#     filename.write_text("".join(f"{key}\t{value}\n" for key, value in settings.items()))
#     cmd = ["perl", paths["bstmatrix"] / "BSTMatrix", "-c", filename, "-s", steps]
#     stage = "spatial_barcodes" if steps == "1" else "matrix"
#     with log_path(config, sample, locus, stage).open("w") as log:
#         subprocess.run(
#             cmd,
#             cwd=output,
#             stdout=log,
#             stderr=subprocess.STDOUT,
#             check=True,
#             env={
#                 **os.environ,
#                 "MPLBACKEND": "Agg",
#                 "BST_UMI_PREVIEWS": str(int(params["umi_previews"])),
#             },
#         )
#     return output
