"""Install the S3000 runtime and reference banks from local distributions."""

import argparse
from pathlib import Path
from shutil import copy2

ROOT = Path(__file__).resolve().parents[1]

# Files used by steps 1, 3, 4 and 5, plus aggregation with an existing segmentation.
BST_FILES = [
    "BSTMatrix",
    "fastq2BcUmi",
    "LinkBcChip",
    "MatrixMake",
    "AllheStat.py",
    "result_en.txt",
    "BSTools/DiffLevelsGeneMatrix.py",
    "BSTools/GeneMatrix.py",
    "BSTools/HERegionSearch.py",
    "BSTools/RoiLevelMatrix.py",
    "BSTools/StdChipModel.py",
    "BSTools/SupspotROI.py",
    "BSTools/UMICountDistPlot.py",
    "BSTools/UMICountDistPlot_white.py",
    "BSTools/levelMatrix.py",
    "barcode_decode/barcodeV2AB_flu_recognition_v2.3.i.pl",
    "barcode_decode/barcodeV3AB_flu_recognition_v2.2.pl",
    "barcode_decode/barcode_filter.pl",
    "barcode_decode/generate_matrix_v1.3.pl",
    "barcode_rec/bc_type_correct.pl",
    "barcode_rec/bc_type_correct_mult_threads_v1.2.pl",
    "barcode_rec/get_reads_bcV2_type_v3.4.pl",
    "barcode_rec/get_reads_bcV3_type_v1.8.pl",
    "barcode_rec/reads_barcode_rec_mult_threads_v1.4.pl",
    "barcode_rec/umi_correct.pl",
    "barcode_rec/umi_correct_mult_threads_v1.3.pl",
    "cell_split/get_mtx.py",
    "gene_mapping/count_sequencing_saturation_v1.3.pl",
    "gene_mapping/seq_saturation_plot_v1.3.r",
    "ref_file/BCV2AB.Sk8.kmerfile",
    "ref_file/BCV2ABbcs.fa",
    "ref_file/BCV3AB.Sk8.kmerfile",
    "ref_file/BCV3ABbcs.fa",
    "ref_file/barcode-index.txt",
    "ref_file/BCV3.barcode-index.txt",
    "tools/filter_bc_v1.1.pl",
]


def install(source, destination, files):
    for name in files:
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        copy2(source / name, target)


def update_plotting(runtime):
    """Make UMI previews optional and update plotting for the shared environment."""
    # The four optional UMI overlays load the full slide separately.
    driver = runtime / "AllheStat.py"
    code = driver.read_text().replace(
        "    os.system(cmd_str)",
        """    if "UMICountDistPlot" not in cmd_str or os.getenv("BST_UMI_PREVIEWS") == "1":
        if os.system(cmd_str):
            raise RuntimeError(f"BSTMatrix step failed: {cmd_str}")""",
    )
    driver.write_text(code)
    for script in (runtime / "BSTools").glob("UMICountDistPlot*.py"):
        code = script.read_text().replace("plt.cm.get_cmap(", "plt.get_cmap(")
        code = code.replace(
            "plt.colorbar(im, shrink=0.75)", "plt.colorbar(im, shrink=0.75, ax=plt.gca())"
        )
        # The vendor draws spots in native image coordinates. Downsample only
        # the finished overlay to the 6-inch, 300 dpi preview canvas.
        code = code.replace(
            "    plt.imshow(he_img)",
            """    scale = min(1, 1800 / max(he_img.shape[:2]))
    preview = cv2.resize(he_img, None, fx=scale, fy=scale, interpolation=cv2.INTER_AREA)
    plt.imshow(preview)""",
        )
        script.write_text(code.replace("Times New Roman", "DejaVu Serif"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bstmatrix", type=Path, required=True)
    parser.add_argument("--allele-bank", type=Path, required=True)
    args = parser.parse_args()
    install(args.bstmatrix, ROOT / "vendor/BSTMatrix", BST_FILES)
    update_plotting(ROOT / "vendor/BSTMatrix")
    banks = [f"allele_bank_Gr_{locus}.csv.gz" for locus in ("CA", "RA", "TA")]
    install(args.allele_bank, ROOT / "resources/allele_bank", banks)
