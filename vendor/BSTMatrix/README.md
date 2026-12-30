# BSTMatrix runtime for S3000

The importer targets the unpacked BIO_MARK release `BSTMatrix_v2.4.f.4_release_20250902`. The original repository lists the [vendor archive](http://www.bmkmanu.com/wp-content/uploads/2025/09/BSTMatrix_v2.4.f.4_release_20250902.zip). Use a trusted copy from the vendor.

Run [the importer](../../scripts/import_resources.py) as described in the [installation guide](../../README.md). It lists each file copied into this directory. The workflow uses the following components.

| Component | Function |
| --- | --- |
| Step 1, fastq2BcUmi | Identify spatial barcodes and correct UMIs |
| Step 3, LinkBcChip | Map the spatial barcodes to chip positions |
| Step 4, MatrixMake | Count UMIs for the annotated sequences |
| Step 5, AllheStat | Build slide matrices at multiple resolutions |
| cell_split/get_mtx.py | Sum level 1 counts over a supplied segmentation |

Spatio-DARLIN writes the two input files normally produced by step 2. The repository environment supplies all interpreters. The importer updates Matplotlib colormap access and color bar placement in the two UMI plotting scripts. It uses the bundled DejaVu Serif font for their legends. After drawing spots in native coordinates, it scales the finished overlay to fit the 1,800-pixel preview canvas. The source image and exported matrices keep their original resolution. The importer also makes the four preview commands optional and propagates failed step 5 subprocesses. Set `bstmatrix.umi_previews` in the analysis YAML to generate the overlays. The wrapper requests the English output description and renders figures with a noninteractive backend.

Use this subset through `spatio-darlin`. The vendor's expression analysis, image segmentation models and reporting tools require additional files. Keep third-party files and copyright notices under their original terms. The Git checkout includes the import instructions and integration code. The local vendor distribution has no explicit redistribution license in its root directory.
