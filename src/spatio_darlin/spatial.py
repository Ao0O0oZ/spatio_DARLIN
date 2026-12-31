"""Combine cell-level RNA counts, DARLIN calls and the registered H&E image."""

import cv2
import pandas as pd
import tifffile

from .config import sample_dir
from .slide import slide_file


def rna_source(directory, sample):
    """Select the same input for validation and export."""
    path = directory / f"{sample}.h5ad"
    if path.is_file():
        return path
    folder = directory / sample
    if not (folder / "matrix.mtx.gz").exists() and (folder / "cell_split/mtx").is_dir():
        return folder / "cell_split/mtx"
    return folder


def read_rna(directory, sample):
    """Preserve RNA cell order and annotations from AnnData or a 10x directory."""
    import scanpy as sc

    folder = rna_source(directory, sample)
    if folder.is_file():
        return sc.read_h5ad(folder)
    adata = sc.read_10x_mtx(folder)
    metadata = folder / "metadata.tsv.gz"
    if metadata.exists():
        annotations = pd.read_csv(metadata, sep="\t", dtype={"cell_bc": str})
        adata.obs = annotations.set_index("cell_bc").loc[adata.obs_names]
    return adata


def lineage_metadata(root, sample, loci):
    """Keep dominant sequences separate from the filtered joint clone assignment."""
    clones = root / "clones"
    calls = []
    for locus in loci:
        table = pd.read_csv(clones / locus / "cells.tsv", sep="\t", dtype={"cell_bc": str})
        dominant = table.loc[table.is_dominant, ["cell_bc", "barcode", "allele"]]
        calls.append(dominant.set_index("cell_bc").add_prefix(f"{locus}_"))

    joint = pd.read_csv(clones / "joint/cells.tsv", sep="\t", dtype={"cell_bc": str})
    joint = joint.set_index("cell_bc", verify_integrity=True)
    # Rank on the complete slide so an RNA subset keeps the same clone identifiers.
    sizes = joint.groupby("joint_clone_id").size().sort_values(ascending=False, kind="stable")
    ids = pd.Series([f"{sample}|clone_{i + 1}" for i in range(len(sizes))], index=sizes.index)
    joint["clone_id"] = joint.joint_clone_id.map(ids)
    joint["clone_allele"] = sample + "|" + joint.joint_clone_id
    joint["clone_size"] = joint.joint_clone_id.map(sizes)
    return pd.concat([*calls, joint.drop(columns="cell_id")], axis=1)


def attach_spatial(adata, config, sample):
    """Map original (x, y) pixel coordinates to micrometers and both image scales."""
    params = config["spatial"]
    um_per_pixel = params.get("sample_um_per_pixel", {}).get(sample, params["um_per_pixel"])
    if um_per_pixel <= 0:
        raise ValueError("Micrometers per pixel must be positive.")

    paths = config["paths"]
    positions = pd.read_csv(
        paths["segmentation"] / sample / "barcodes_pos.tsv.gz",
        sep="\t",
        names=["cell_bc", "x", "y"],
        dtype={"cell_bc": str},
    ).set_index("cell_bc", verify_integrity=True)
    xy = positions.loc[adata.obs["cell_bc"]].to_numpy(dtype=float)
    adata.obsm["spatial_px"] = xy
    adata.obsm["spatial"] = xy * um_per_pixel

    image = tifffile.imread(slide_file(config, sample, "HE.tif"))
    images = {}
    scales = {"spot_diameter_fullres": params["marker_diameter_px"] * um_per_pixel}
    for key in ("hires", "lowres"):
        limit = params[f"{key}_max_size"]
        ratio = min(1.0, limit / max(image.shape[:2])) if limit else 1.0
        images[key] = cv2.resize(image, None, fx=ratio, fy=ratio, interpolation=cv2.INTER_AREA)
        # Scanpy and Squidpy multiply spatial coordinates by this factor for display.
        scales[f"tissue_{key}_scalef"] = ratio / um_per_pixel

    adata.uns["spatial"] = {
        sample: {
            "images": images,
            "scalefactors": scales,
            "metadata": {"coordinate_unit": "um", "um_per_pixel": um_per_pixel},
        }
    }


def export_anndata(config, sample):
    """Write one spatial AnnData per slide, including RNA cells without clone calls."""
    root = sample_dir(config, sample)
    adata = read_rna(config["paths"]["rna"], sample)
    # RNA indices can be segmentation labels or sample-prefixed cell identifiers.
    labels = adata.obs_names.str.removeprefix(f"{sample}_")
    if not labels.is_unique:
        raise ValueError("RNA cell labels must be unique within a slide.")
    if adata.obs_names.name == "cell_bc":
        adata.obs.index.name = None
    adata.obs["cell_bc"] = labels
    adata.obs["sample"] = sample
    calls = lineage_metadata(root, sample, config["loci"])
    adata.obs = adata.obs.join(calls, on="cell_bc")
    # Categories preserve missing calls even when every observed sequence is unique.
    for name in calls.select_dtypes(include="object"):
        adata.obs[name] = adata.obs[name].astype("category")

    attach_spatial(adata, config, sample)
    path = root / f"{sample}.h5ad"
    adata.write_h5ad(path, compression="lzf")
    return path
