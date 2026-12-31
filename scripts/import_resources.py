"""Copy the S3000 V2 barcode references and allele banks from local directories."""

import argparse
from pathlib import Path
from shutil import copy2

ROOT = Path(__file__).resolve().parents[1]
BARCODES = ("BCV2ABbcs.fa", "BCV2AB.Sk8.kmerfile", "barcode-index.txt")
BANKS = tuple(f"allele_bank_Gr_{locus}.csv.gz" for locus in ("CA", "RA", "TA"))


def install(source, destination, files):
    for name in files:
        if not (source / name).is_file():
            raise FileNotFoundError(source / name)
    destination.mkdir(parents=True, exist_ok=True)
    for name in files:
        target = destination / name
        if not target.exists() or not target.samefile(source / name):
            copy2(source / name, target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--barcode-reference", type=Path, required=True, help="V2 reference folder")
    parser.add_argument("--allele-bank", type=Path, required=True)
    args = parser.parse_args()
    install(args.barcode_reference, ROOT / "resources/barcode", BARCODES)
    install(args.allele_bank, ROOT / "resources/allele_bank", BANKS)
