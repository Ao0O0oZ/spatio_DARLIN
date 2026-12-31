# Spatio-DARLIN

Identify spatial lineage clones from BMKMANU S3000 slides. The workflow pairs lineage reads with spatial barcodes, corrects sequencing errors, calls alleles and assigns joint clones across CA, RA and TA.

For each slide, provide paired FASTQ files, chip coordinates, an H&E image, cell segmentation and the matching RNA expression matrix. The final file, `results/<sample>/<sample>.h5ad`, contains the RNA cells, their lineage calls and the H&E image.

## Workflow

![Read structure, lineage barcode correction and spatial aggregation for BMKMANU S3000](figures/workflow_BMKS3000.png)

The diagram shows the CA read structure and the preprocessing steps shared by CA, RA and TA. For the cell aggregation step, this workflow uses the spot-to-cell assignments from the matching RNA experiment.

## Installation

Run the following commands from the repository root on Linux x86-64. Pixi installs the Python package and builds the S3000 V2 extension with Rust and maturin. The initial build needs access to the pinned Cargo dependencies.

```bash
pixi install --locked
pixi run spatio-darlin --help
```

To use Conda instead, create the environment and install the package from this checkout.

```bash
conda env create -f environment.yml
conda activate spatio-darlin
python -m pip install -e .
spatio-darlin --help
```

With Conda active, omit `pixi run` from subsequent commands.

### Install local resources

The Rust extension uses three S3000 V2 files from the original `ref_file/` directory of the BIO_MARK BSTMatrix v2.4.f.4 distribution. Supply `BCV2ABbcs.fa`, `BCV2AB.Sk8.kmerfile` and `barcode-index.txt` together. The importer copies these three files to `resources/barcode/` and the three allele banks to `resources/allele_bank/`. Both sets of reference data stay local and are excluded from Git. The pipeline runs without vendor programs, Perl or R.

```bash
pixi run python scripts/import_resources.py \
    --barcode-reference /path/to/ref_file \
    --allele-bank /path/to/allele_bank
```

## Input data

The tutorial uses the S3000 directory as `data/`. The example below shows the files for `L0927_Brain`. Set the sample name, loci and directories in [config.yaml](config.yaml). Relative paths start at the configuration file.

```text
data/
├── lineage/
│   ├── L0927_Brain_CA_R1.fastq.gz
│   ├── L0927_Brain_CA_R2.fastq.gz
│   ├── L0927_Brain_RA_R1.fastq.gz
│   ├── L0927_Brain_RA_R2.fastq.gz
│   ├── L0927_Brain_TA_R1.fastq.gz
│   └── L0927_Brain_TA_R2.fastq.gz
├── images/
│   ├── L0927_Brain-HE.txt
│   ├── L0927_Brain-HE.tif
│   └── L0927_Brain-FL.tif
├── mRNA/processed/L0927_Brain/
│   ├── matrix.mtx.gz
│   ├── features.tsv.gz
│   ├── barcodes.tsv.gz
│   └── metadata.tsv.gz
└── segmentation/cell/L0927_Brain/
    ├── all_barcode_num.txt
    └── barcodes_pos.tsv.gz
```

| Input | Format and purpose |
| --- | --- |
| Paired reads | One `<sample>_<locus>_R1.fastq.gz` and `_R2.fastq.gz` pair per locus. Both mates can also use `.fq.gz`. R1 carries the spatial barcode and UMI. R2 contains the DARLIN sequence. |
| Slide files | `-HE.txt` maps barcodes to positions. `-HE.tif` supplies the H&E image. The fluorescence image `-FL.tif` is optional with H&E and existing segmentation. |
| Segmentation | `all_barcode_num.txt` contains tab-separated spot and cell IDs without a header. `barcodes_pos.tsv.gz` contains the matching cell positions. Set `matrix.cellbin` to `false` to export spatial matrices alone. |
| RNA expression | A 10x gene expression matrix per slide, with optional cell annotations in `metadata.tsv.gz`. Alternatively supply `data/mRNA/processed/<sample>.h5ad`. Cell IDs must match segmentation labels, optionally prefixed with `<sample>_`. |
| Allele banks | The importer places `allele_bank_Gr_<locus>.csv.gz` in `resources/allele_bank/`. Each table supplies `allele`, `normalized_count` and `sample_count`. |

See the [input guide](docs/input.md#rna-expression) for Seurat conversion and RNA file formats. Set `output.export_anndata: false` to run lineage analysis without RNA expression.

## Analyze a slide

Use `check` to [validate configuration and inputs](docs/configuration.md#check-inputs-before-a-run) without creating analysis files. The same checks run automatically before analysis. Provide explicit reference paths relative to the YAML file or use absolute paths.

```bash
pixi run spatio-darlin check --config config.yaml
```

Start the analysis with the same configuration.

```bash
pixi run spatio-darlin run --config config.yaml
```

The command processes one locus at a time, then integrates the retained alleles and exports one AnnData file per slide. It reruns the selected stages. Use a separate output directory when comparing parameter sets.

| Stage | Reads | Produces |
| --- | --- | --- |
| `preprocess` | FASTQ pairs | Trimmed pairs, spatial counts, molecule table and length histogram |
| `barcode-qc` | Raw molecule table and length histogram | Corrected molecules, annotated sequences and QC plots |
| `matrix` | Corrected molecules and slide data | Spatial matrices and cell matrices |
| `clone-qc` | Cell matrices, annotations and allele banks | Per-locus cell and allele tables |
| `integrate` | Per-locus clone tables | Joint assignments and clone sizes |
| `export` | RNA expression, segmentation coordinates, H&E and clone calls | Spatial AnnData with one row per RNA cell |

To update clone calls and the final AnnData after changing the allele frequency cutoff, run the downstream stages.

```bash
pixi run spatio-darlin clone-qc --config config.yaml
pixi run spatio-darlin integrate --config config.yaml
pixi run spatio-darlin export --config config.yaml
```

To inspect one locus, select a configured sample and locus. A run restricted with `--locus` stops before integration.

```bash
pixi run spatio-darlin run --sample L0927_Brain --locus CA
```

## Spatial RNA and lineage data

The L0927_Brain file contains 64,948 RNA cells and 25,539 genes. Of these cells, 31,806 have a joint clone assignment. The two additional assignments in `clones/joint/cells.tsv` have no corresponding RNA cell.

```python
import scanpy as sc

adata = sc.read_h5ad("results/L0927_Brain/L0927_Brain.h5ad")
fields = ["CA_barcode", "RA_barcode", "TA_barcode", "clone_allele", "clone_id"]
print(adata.obs.loc[adata.obs.clone_id.notna(), fields].head())
```

Coordinates in `obsm["spatial"]` are in µm. The default calibration is 1 µm per pixel. L0927_Brain uses 0.34 µm per pixel (11.9 µm over 35 pixels). Both H&E resolutions and their scale factors are stored in `uns["spatial"]`. See the [AnnData fields and Squidpy example](docs/output.md#spatial-anndata).

## Tutorials

Launch `pixi run jupyter lab` and choose the Python kernel from this environment.

1. [Barcode QC](tutorials/01_barcode_qc.ipynb) compares trimmed read lengths, barcode dominance and reads per UMI across CA, RA and TA.
2. [Clone identification](tutorials/02_clone_identification.ipynb) shows the filtering decisions at each locus and follows a joint clone back to its member cells. It also exports the RNA object and overlays the three loci on H&E.

For the L0927_Brain reference run, 39,022 retained cell–allele observations represent 31,808 distinct cells in 13,599 joint clones. Use [the output guide](docs/output.md) to choose the table appropriate to your analysis.

## Reuse completed matrices

The second tutorial and downstream commands need only the cell matrices, sequence annotations and allele banks. To repeat spatial mapping and cell aggregation with a new segmentation, keep the `intermediate/<locus>/molecules/` directories and run `pixi run spatio-darlin matrix`. The Rust implementation writes the whole Level 1 grid and, when enabled, the cell matrix. Only the optional AnnData export opens the H&E image.

For a previous BSTMatrix analysis, start with the current [config.yaml](config.yaml) and choose a fresh output directory. Use `paths.barcode_reference` and `spatial_barcode` for the Rust workflow. The migration checker can read archived outputs without installing the old programs.

### Check a migration

Use the previous S3000 run with its intermediate files and the original segmentation. The checker compares spatial statistics, filtered molecules, barcode assignments, Level 1 positions, cell IDs, features and both sparse matrices. It exits with a nonzero status on a mismatch. See the [four-slide validation results](docs/validation.md).

```bash
pixi run python scripts/validate_matrices.py results/L0927_Brain baseline/L0927_Brain \
  --grid baseline/L0927_Brain/matrices/CA/level_1 \
  --segmentation data/segmentation/cell/L0927_Brain
```

## Reference

- [Input files](docs/input.md)
- [Configuration and thresholds](docs/configuration.md)
- [Methods and reference results](docs/methods.md)
- [Output tables and matrices](docs/output.md)

The analysis uses [darlin-core](https://github.com/JarningGau/darlin-core) for allele annotation and [MosaicLineage](https://github.com/ShouWenWang-Lab/MosaicLineage) for joint clone assignment. See the [Spatio-DARLIN paper](https://www.nature.com/articles/s41592-026-03151-5) for experimental details.

Run `pixi run test` for the small regression tests and `pixi run lint` for code checks. The tests run without the slide data.
