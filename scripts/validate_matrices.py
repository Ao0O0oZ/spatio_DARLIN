"""Compare a Rust run against V2 reference assignments and the legacy Level 1 grid."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from itertools import zip_longest
from math import isclose
from pathlib import Path

import numpy as np


def grid(level):
    """Recover chip coordinates from the vendor's 1000-unit display grid."""
    dx = 1000 / 42 / 46
    dy = dx * np.sqrt(3) / 2
    ids = np.full((2235, 1931), -1, dtype=np.int32)
    with gzip.open(level / "barcodes_pos.tsv.gz", "rt") as f:
        for i, line in enumerate(f):
            name, x, y = line.split()
            r = round(float(y) / dy) - 1
            c = round(float(x) / dx + (r % 2) / 2) - 1
            if name != f"L1_{i}" or ids[r, c] != -1:
                raise ValueError(f"Unexpected grid at {name}")
            ids[r, c] = i
    if np.any(ids < 0):
        raise ValueError("Incomplete reference grid")
    return ids


def read_counts(directory):
    with gzip.open(directory / "matrix.mtx.gz", "rt") as f:
        next(f)
        next(f)
        nrows, ncols, nnz = map(int, next(f).split())
        data = Counter()
        for line in f:
            r, c, v = map(int, line.split())
            if not (1 <= r <= nrows and 1 <= c <= ncols and v > 0):
                raise ValueError(f"Invalid matrix entry in {directory}")
            data[r - 1, c - 1] += v
        if len(data) != nnz:
            raise ValueError(f"Incorrect nnz in {directory}")
    return (nrows, ncols), data


def check_grid(level, reference):
    with (
        gzip.open(level / "barcodes.tsv.gz", "rt") as names,
        gzip.open(level / "barcodes_pos.tsv.gz", "rt") as positions,
        gzip.open(reference / "barcodes_pos.tsv.gz", "rt") as expected,
    ):
        for name, pos, ref in zip_longest(names, positions, expected):
            if None in (name, pos, ref):
                return False
            key, x, y = pos.split()
            old_key, a, b = ref.split()
            if not (
                name.strip() == key == old_key
                and isclose(float(x), float(a), abs_tol=1e-12, rel_tol=0)
                and isclose(float(y), float(b), abs_tol=1e-12, rel_tol=0)
            ):
                return False
    return True


def different_rows(actual, expected):
    """Ignore row order but preserve the multiplicity of repeated records."""
    with actual.open() as a, expected.open() as b:
        delta = Counter(a)
        delta.subtract(b)
    return sum(map(abs, delta.values()))


def read_features(directory):
    with gzip.open(directory / "features.tsv.gz", "rt") as f:
        return [line.split()[0] for line in f]


def membership(segmentation, occupied):
    cells = {}
    links = defaultdict(list)
    with (segmentation / "all_barcode_num.txt").open() as f:
        for line in f:
            spot, cell = line.split()
            i = int(spot.removeprefix("L1_"))
            j = cells.setdefault(cell, len(cells))
            if i in occupied:
                links[i].append(j)
    return cells, links


def verify(dest, reference, molecules, mapping, segmentation, ids):
    old = (reference / "03.LinkBcChip/out.barcode_pos.tsv").read_text().splitlines()
    new = mapping.read_text().splitlines()
    spots = {}
    for line in old:
        name, by, bx, y, x = line.split()
        spots[name] = int(ids[int(by) * 52 + int(y), int(bx) * 46 + int(x)])
    lb = {}
    expected = Counter()
    with molecules.open() as f:
        for line in f:
            tag, _, seq, _ = line.split()
            row = lb.setdefault(seq, len(lb))
            if tag in spots:
                expected[row, spots[tag]] += 1

    cells, links = membership(segmentation, {i for _, i in expected})
    cell_counts = Counter()
    for (row, i), value in expected.items():
        for j in links[i]:
            cell_counts[row, j] += value
    with gzip.open(dest / "cellbin/barcodes.tsv.gz", "rt") as f:
        cell_ids_match = [s.strip() for s in f] == list(cells)
    report = {
        "reference_mappings": len(old),
        "extra_mappings": (Counter(new) - Counter(old)).total(),
        "missing_mappings": (Counter(old) - Counter(new)).total(),
        "cell_ids_match": cell_ids_match,
    }
    for level, columns, counts in [
        ("level_1", ids.size, expected),
        ("cellbin", len(cells), cell_counts),
    ]:
        shape, actual = read_counts(dest / level)
        report[level] = {
            "shape": shape,
            "nnz": len(actual),
            "umi": sum(actual.values()),
            "shape_match": shape == (len(lb), columns),
            "features_match": read_features(dest / level) == list(lb),
            "different_entries": sum(actual[k] != counts[k] for k in actual.keys() | counts.keys()),
        }
    report["matrices_match"] = cell_ids_match and all(
        report[k]["shape_match"]
        and report[k]["features_match"]
        and report[k]["different_entries"] == 0
        for k in ("level_1", "cellbin")
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample", type=Path, help="New sample directory")
    parser.add_argument("reference", type=Path, help="Baseline sample directory")
    parser.add_argument("--grid", required=True, type=Path, help="Vendor level_1 directory")
    parser.add_argument("--segmentation", required=True, type=Path)
    parser.add_argument("--loci", nargs="+", default=["CA", "RA", "TA"])
    args = parser.parse_args()
    ids = grid(args.grid)
    passed = True
    checked = {}
    for locus in args.loci:
        old = args.reference / "intermediate" / locus / "bstmatrix"
        new = args.sample / "intermediate" / locus
        dest = args.sample / "matrices" / locus
        result = verify(
            dest,
            old,
            old / "02.Umi2Gene/out.umi_gene.tsv",
            new / "spot_mapping.tsv",
            args.segmentation,
            ids,
        )
        result["spatial_diff"] = different_rows(
            new / "molecules/spatial.tsv", old / "01.fastq2BcUmi/out.full_stat"
        )
        result["filtered_diff"] = different_rows(
            new / "molecules/out.umi_gene.tsv", old / "02.Umi2Gene/out.umi_gene.tsv"
        )
        # Level 1 files are normally hard-linked across loci.
        level = dest / "level_1"
        pair = (level / "barcodes.tsv.gz", level / "barcodes_pos.tsv.gz")
        key = tuple((p.stat().st_dev, p.stat().st_ino) for p in pair)
        if key not in checked:
            checked[key] = check_grid(level, args.grid)
        result["grid_match"] = checked[key]
        for name in ("level_1", "cellbin"):
            previous = args.reference / "matrices" / locus / name
            if (previous / "matrix.mtx.gz").exists() and not previous.samefile(dest / name):
                result[name]["existing_match"] = read_counts(previous) == read_counts(dest / name)
        result["passed"] = (
            result["matrices_match"]
            and result["grid_match"]
            and not result["extra_mappings"]
            and not result["missing_mappings"]
            and not result["spatial_diff"]
            and not result["filtered_diff"]
            and all(result[k].get("existing_match", True) for k in ("level_1", "cellbin"))
        )
        print(json.dumps({"sample": args.sample.name, "locus": locus, **result}))
        passed &= result["passed"]
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()
