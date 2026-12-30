# Input files

The default layout for the tutorial is shown below. To use another layout, edit the directory fields in [config.yaml](../config.yaml). If you already have an S3000 directory with this layout, link it to the repository as `data` with `ln -s /path/to/S3000 data`.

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

## Read pairs

Use `<sample>_<locus>_R1.fastq.gz` and `<sample>_<locus>_R2.fastq.gz`. Both mates may instead end in `.fq.gz`. R1 carries spatial and UMI information. R2 contains the lineage sequence. Keep the mates in the same order.

## Slide data

The vendor decoding table `<sample>-HE.txt` links spatial barcodes to the chip. The H&E image provides tissue boundaries. The fluorescence image is optional when using H&E and precomputed segmentation.

Use the cell map and positions from the **same slide**. The tab-separated `all_barcode_num.txt` maps each level 1 barcode to a cell label, without a header. The workflow copies the matching cell positions from `barcodes_pos.tsv.gz`. To export spatial matrices without segmentation, set `matrix.cellbin` to `false`.

Use simple sample names and paths. The vendor tools pass absolute paths to shell commands. Use letters, digits, underscores, dots and hyphens in directory names. Avoid spaces and shell metacharacters.

## RNA expression

Store RNA inputs under `paths.rna` (default `data/mRNA/processed/`). The exporter first looks for `<sample>.h5ad`, with cells as rows and genes as columns. It keeps the expression matrix and existing annotations and sets the spatial fields from the matching segmentation and image. Use the original RNA object as input, before adding DARLIN columns.

Alternatively provide a 10x v3 directory at `<sample>/` containing the following files.

| File | Contents |
| --- | --- |
| `matrix.mtx.gz` | Sparse gene-by-cell counts in Matrix Market format. |
| `features.tsv.gz` | Gene ID, gene name and `Gene Expression`, tab-separated without a header. |
| `barcodes.tsv.gz` | One RNA cell label per line, in matrix column order. |
| `metadata.tsv.gz` | Optional tab-separated annotations with a header and a unique `cell_bc` column matching the RNA labels. |

Each RNA label must match one segmentation label in `barcodes_pos.tsv.gz`. A sample prefix is allowed, for example `L0927_Brain_cell_248` for `cell_248`. The position file has three tab-separated columns without a header, in the order cell label, x pixel and y pixel. Use positions registered to the original H&E image.

The L0927_Brain example starts from a Seurat v5 object with a single counts layer in the active Spatial assay. Run this one-time conversion in an R environment with SeuratObject, Matrix and qs installed. It writes counts and cell metadata and uses the feature names as both gene IDs and names.

```bash
Rscript scripts/export_seurat_counts.R /path/to/L0927_Brain.Seurat5.4.qs data/mRNA/processed/L0927_Brain
```

## Allele banks

The local importer reads `allele_bank_Gr_CA.csv.gz`, `allele_bank_Gr_RA.csv.gz` and `allele_bank_Gr_TA.csv.gz`. Each compressed CSV contains one row per allele. The required columns are `allele`, `sample_count` and `normalized_count`. Use banks generated with the same annotation convention as the current analysis.

## Working space

The L0927_Brain FASTQ pairs occupy about 23 GB. Allow additional space for trimmed reads, temporary files, vendor output and matrices. The integration step constructs dense pairwise arrays whose memory use grows quadratically with the number of distinct allele combinations. Run large slides on a high-memory machine.
