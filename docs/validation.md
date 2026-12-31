# S3000 V2 matrix validation

All 12 FASTQ pairs in the local `data/lineage` directory were processed, covering four slides and three loci per slide. Cutadapt processed 471,153,584 read pairs and retained 220,457,623. The run used three Cutadapt workers and four Rust decoder threads per job, with QC plots disabled. All results went to `results/validation/` to preserve the existing baseline.

## Matrix comparisons

All 24 sparse matrices agreed with their references at every entry. Spatial statistics, filtered molecule records including duplicate counts, and 3,529,176 barcode assignments across loci matched. Each Level 1 grid had 4,315,785 spots with matching labels and display coordinates to within 1e-12. Feature order, cell order and full dimensions also matched. The Matrix Market files store LB rows and spot or cell columns.

| Slide | Locus | LBs | Segmented cells | Spot nonzeros | Cell nonzeros | Spot UMIs | Cell UMIs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| L0927_Brain | CA | 2,764 | 64,985 | 3,872 | 3,995 | 3,924 | 4,133 |
| L0927_Brain | RA | 19,252 | 64,985 | 75,964 | 58,531 | 80,941 | 87,598 |
| L0927_Brain | TA | 19,025 | 64,985 | 99,202 | 70,639 | 111,430 | 122,494 |
| Y003_SI_Doud | CA | 5,316 | 147,797 | 11,266 | 10,726 | 12,379 | 13,132 |
| Y003_SI_Doud | RA | 3,445 | 147,797 | 11,664 | 9,825 | 12,858 | 13,952 |
| Y003_SI_Doud | TA | 13,352 | 147,797 | 89,781 | 57,567 | 107,010 | 116,746 |
| Y004_SI_Doud | CA | 4,659 | 180,167 | 9,313 | 9,778 | 10,113 | 11,526 |
| Y004_SI_Doud | RA | 17,911 | 180,167 | 86,428 | 71,326 | 97,987 | 114,073 |
| Y004_SI_Doud | TA | 16,648 | 180,167 | 100,965 | 69,305 | 123,057 | 142,803 |
| Y007_SI_Doud | CA | 3,370 | 180,902 | 6,192 | 6,989 | 6,548 | 7,622 |
| Y007_SI_Doud | RA | 14,028 | 180,902 | 63,805 | 58,262 | 69,721 | 82,685 |
| Y007_SI_Doud | TA | 11,430 | 180,902 | 64,090 | 51,657 | 72,738 | 86,981 |

Each mapped molecule contributes one UMI. A spot assigned to multiple cells contributes to each cell, so the two UMI totals can differ.

## References and reproducibility

- For L0927_Brain, both matrices at all three loci were also compared directly to the saved BSTMatrix run.
- For the other slides, the references used BSTMatrix v2.4.f.4 read assignments, the existing Python barcode filters and the vendor V2 optical mapper. A separate Python counter projected those records onto the vendor Level 1 grid and through each slide's segmentation. This comparison did not run the vendor's full reporting pipeline.
- For all four slides the workflow completed joint clone assignment. L0927_Brain had 31,808 assigned cells and 13,599 joint clones, with identical per-cell assignments to the saved run. It was the only slide with processed RNA. All 84 HDF5 objects in the exported AnnData matched the baseline by content, including expression, cell annotations, coordinates and images. Of 64,948 RNA cells, 31,806 had clone assignments.

Run the [migration check](../README.md#check-a-migration) once per slide. The baseline needs `01.fastq2BcUmi/out.full_stat`, `02.Umi2Gene/out.umi_gene.tsv` and `03.LinkBcChip/out.barcode_pos.tsv` under each locus's `intermediate/<locus>/bstmatrix/` directory. The checker uses saved matrices as an additional comparison when available. For this run the three Y slides have their reference intermediates next to the Rust intermediates. Use the same sample directory for both arguments in that case. Use the original L0927_Brain CA Level 1 directory as the grid for all four slides.

Local files include the per-locus counts in `results/validation/summary.tsv` and the detailed checks in `results/validation/<sample>/check.jsonl`.

## Aggregation timing

A separate sequential replay used the same 12 inputs once each. The vendor `cell_split/get_mtx.py` script read each verified Level 1 matrix and its original segmentation. Every cell matrix, feature table and cell label list matched Rust. The copied cell positions also matched the segmentation files.

| Operation | Total for 12 runs | Median per run |
| --- | ---: | ---: |
| Rust in-process call to count mapped molecules and write both matrices | 5.422 s | 0.403 s |
| Vendor Python subprocess to aggregate an existing spot matrix into cells | 62.722 s | 4.862 s |

The Rust timer includes reading the filtered molecules, features, precomputed barcode mapping and segmentation. The vendor timer includes interpreter startup, input loading and summary statistics. Neither includes read processing, optical mapping, writing the shared grid or downstream clone analysis. The timings describe this local replay only. See `results/validation/aggregation.tsv` for individual measurements.
