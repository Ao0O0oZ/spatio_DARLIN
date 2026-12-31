# Output guide

Every sample has its own directory. A complete run of the tutorial creates the following files under `results/L0927_Brain/`. CA illustrates the layout repeated for RA and TA.

```text
L0927_Brain/
├── L0927_Brain.h5ad
├── config.yaml
├── summary.tsv
├── matrices/CA/
│   ├── alleles.tsv
│   ├── cellbin/
│   └── level_1/
├── clones/
│   ├── CA/
│   │   ├── cells.tsv
│   │   └── alleles.tsv
│   └── joint/
│       ├── cells.tsv
│       ├── clones.tsv
│       └── alleles.tsv
├── qc/
│   ├── barcode_qc.tsv
│   ├── clone_qc.tsv
│   ├── CA_read_lengths.tsv
│   └── figures/
├── intermediate/CA/
│   ├── cutadapt/
│   ├── spot_mapping.tsv
│   └── molecules/
└── logs/
```

## Spatial AnnData

The final `<sample>.h5ad` keeps the RNA cell order and expression values. Cells without a clone assignment remain in the object. Missing calls stay empty. For the full set of lineage assignments, including cells absent from the RNA matrix, see `clones/joint/cells.tsv`.

| Field | Contents |
| --- | --- |
| `X`, `var` | RNA expression and gene annotations. The 10x input supplies sparse UMI counts. |
| `obs["sample"]`, `obs["cell_bc"]` | Slide name and original segmentation label. |
| `obs["CA_barcode"]`, `RA_barcode`, `TA_barcode` | Dominant corrected sequence at each locus. A tie leaves the field empty. |
| `obs["CA_allele"]`, `RA_allele`, `TA_allele` | Mutation annotation for each dominant sequence, including common and unedited calls. |
| `obs["joint_clone_id"]`, `joint_allele_num` | Integrated allele combination and number of distinct alleles in the clone. A member cell can lack calls at some of these loci. |
| `obs["clone_allele"]` | Sample name followed by a vertical bar and the integrated allele combination. |
| `obs["clone_id"]`, `clone_size` | Short ID such as `L0927_Brain\|clone_1` and member count. IDs rank clones by decreasing size across the complete slide, breaking ties by joint label. Rankings can change after refiltering. |
| `obsm["spatial"]`, `obsm["spatial_px"]` | Cell centers as (x, y) in µm and original H&E pixels, respectively. The origin is at the top left. |
| `uns["spatial"][sample]` | H&E images (`hires` and `lowres`), scale factors and calibration metadata. |

In an environment with Squidpy installed, overlay expression without rescaling coordinates manually.

```python
import scanpy as sc
import squidpy as sq

sample = "L0927_Brain"
adata = sc.read_h5ad(f"results/{sample}/{sample}.h5ad")
sq.pl.spatial_scatter(adata, library_id=sample, img_res_key="hires", color="nGene")
```

For custom plots, multiply `obsm["spatial"]` by `tissue_hires_scalef` or `tissue_lowres_scalef` from the slide's `scalefactors`. Each factor converts µm to pixels on that image. The plotted diameter `spot_diameter_fullres` is in µm. Distance calculations can use `obsm["spatial"]` directly.

## Choose a table

| Question | File | One row represents |
| --- | --- | --- |
| Which clone contains this cell? | `clones/joint/cells.tsv` | One assigned cell |
| How large is each clone? | `clones/joint/clones.tsv` | One joint clone |
| Which loci support the assignment? | `clones/joint/alleles.tsv` | One retained cell–locus observation |
| Why was a call rejected? | `clones/CA/cells.tsv` | One annotated cell–sequence pair, including failed calls |
| Which cells carry a particular allele? | `clones/CA/alleles.tsv` | One retained single-locus allele |
| What mutation corresponds to this sequence? | `matrices/CA/alleles.tsv` | One corrected barcode sequence |

### Joint calls

`cell_id` combines the sample name and segmentation label with an underscore. `cell_bc` is the original segmentation label. In `cells.tsv`, `joint_clone_id` identifies the clone and `joint_allele_num` counts its distinct alleles. The joint label joins locus-prefixed alleles with `@`. Group by sample as well as clone ID when combining independent slides.

In `clones.tsv`, use `n_cells` for clone size and `n_alleles` for the number of distinct alleles. In the detailed `alleles.tsv`, `joint_clone_id_tmp` describes the observed combination in an individual cell, with `nan` for missing loci. MosaicLineage supplies `RNA_id` and `joint_prob`. Its `UMI_count` and `clone_size` refer to the single-locus allele summary. They repeat across cells carrying that allele.

### Single-locus calls

The `cells.tsv` columns `n_umi`, `cell_umi` and `fraction` give the barcode count, total annotated UMI count and their ratio in that cell. The flags `is_dominant`, `is_edited` and `is_rare` are independent. A retained call satisfies all three.

The per-locus `alleles.tsv` uses the column names expected by MosaicLineage. `CB` lists cell barcodes separated by commas, `CB_N` counts those cells, and `UMI_count` sums support. `sample_count` and `normalized_count` come from the allele bank.

## Matrices

Each matrix directory contains `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz` and `barcodes_pos.tsv.gz`. Rows correspond to corrected sequences and columns to bins or segmented cells. Values count UMIs. Join the first feature column to `barcode` in the parent directory's `alleles.tsv`. Both matrices share this annotation table.

## QC and logs

`summary.tsv` reports cell–allele observations, assigned cells and distinct joint clones. The QC tables report cumulative stage counts by locus. A blank field indicates that the metric was not defined at that stage. Read-length files count trimmed R2 reads for each length in bases.

The barcode QC tutorial shows seven figures for the three example loci. With `output.save_figures` enabled, the same plots are saved in `qc/figures/` using the configured file extension.

| File | What to inspect |
| --- | --- |
| `read_length.pdf` | Trimmed R2 length densities for all three loci on a common length axis. Each density integrates to one. |
| `<locus>_barcode_fraction.pdf` | Distribution of read fractions and their relationship to read support before the dominance filter. The dashed line marks the minimum fraction. |
| `<locus>_reads_per_umi.pdf` | Spot-level reads versus UMIs, colored by their ratio, and the number of spots retained at each candidate ratio cutoff. |

The work directory retains trimmed FASTQ files, per-locus block coordinates (`spot_mapping.tsv`), raw molecule and length tables, corrected molecules, UMI statistics and darlin-core annotations. The matrix log gives the number of mapped tags, unmapped molecules, nonzero entries and segmented cells. The fixed Level 1 labels and coordinates are cached under `intermediate/chip/` and hard-linked into each locus when possible. Treat these shared files as read-only.
