# Analysis settings

Edit [config.yaml](../config.yaml) once for all loci. The command line and tutorials use the same file. A copy with resolved paths is written to each sample directory. The tab-delimited BSTMatrix settings in the work directory are generated automatically.

## Samples and paths

| Key | Default | Meaning |
| --- | --- | --- |
| `samples` | `[L0927_Brain]` | Slide identifiers used in filenames. List multiple slides to process them independently. |
| `loci` | `[CA, RA, TA]` | Arrays to process, in the order used to build joint labels. The three references are Col1a1, Rosa and Tigre. |
| `paths.fastq` | `data/lineage` | Paired reads. |
| `paths.rna` | `data/mRNA/processed` | Parent of RNA matrix directories or per-slide H5AD files. |
| `paths.images` | `data/images` | Image and chip decoding table. |
| `paths.segmentation` | `data/segmentation/cell` | Parent of the per-sample segmentation directories. |
| `paths.allele_bank` | `resources/allele_bank` | Reference frequencies for each locus. |
| `paths.bstmatrix` | `vendor/BSTMatrix` | Directory containing the BSTMatrix entry point and associated scripts. |
| `paths.output` | `results` | Parent directory for all sample results. |

## Primer trimming and spatial decoding

| Key | Default | Meaning |
| --- | ---: | --- |
| `cutadapt.threads` | 8 | Worker count for each trimming pass. |
| `cutadapt.primer_length` | 15 | Number of bases next to the insert at each end. The whole selected fragment must overlap the read. |
| `cutadapt.quality_cutoff` | 10 | Phred cutoff for 3′ quality trimming. |
| `cutadapt.min_read_length` | 10 | Minimum retained length in bases for each mate after each pass. |
| `cutadapt.error_rate` | 0 | Allowed primer matching error fraction. Zero requires an exact match. |
| `bstmatrix.threads` | 24 | Workers for spatial barcode and UMI extraction. |
| `bstmatrix.barcode_type` | V2 | Barcode reference matched to the chip chemistry. The importer includes V2 and V3. The example uses V2. |
| `bstmatrix.umi_previews` | false | Render four optional whole-slide UMI overlays in the BSTMatrix work directory. Each opens the full tissue image. These previews are independent of the QC plots and count matrices. |
| `bstmatrix.detect_internal_background` | false | Detect internal blank areas during tissue identification. |
| `bstmatrix.grayscale_threshold` | 200 | Grayscale cutoff for the H&E tissue mask. |
| `bstmatrix.fluorescence_channel` | 2 | Zero-based fluorescence channel in the vendor configuration. Inactive for the example H&E image. |
| `bstmatrix.fluorescence_threshold` | 15 | Threshold for fluorescence-based tissue detection. Inactive for the example H&E image. |

## Barcode correction and annotation

The five `barcode_qc` settings operate in the order shown. Corrected barcode fractions use read counts, whereas downstream dominance uses UMI counts.

| Key | Default | Retention rule |
| --- | ---: | --- |
| `barcode_qc.min_reads_per_molecule` | 2 | At least this many reads for a raw sequence within a spot and UMI. |
| `barcode_qc.error_rate` | 0.02 | Maximum clustering distance is `max(1, ceil(length × error_rate))`. Sequences of different lengths are clustered separately. |
| `barcode_qc.min_dominant_fraction` | 0.8 | A corrected barcode must account for at least this fraction of the retained reads in the spot–UMI group. |
| `barcode_qc.min_reads_per_umi_ratio` | 10 | Each spot needs at least this many reads per distinct UMI on average after the fraction filter. |
| `barcode_qc.min_reads_per_corrected_molecule` | 10 | Each surviving corrected sequence within a spot and UMI needs this many reads. |
| `allele.min_sequence_length` | 20 | Minimum sequence length in bases passed to the darlin-core annotation routine. |

## Matrices, clone calls and output

| Key | Default | Meaning |
| --- | --- | --- |
| `matrix.levels` | `[1, 2, 3, 4, 5, 6, 7, 9, 18]` | Spatial resolutions to export. BSTMatrix still builds all S3000 levels internally. Use `[]` to export only cell matrices. |
| `matrix.cellbin` | true | Aggregate level 1 spots into segmented cells. When false, a complete run stops after spatial matrix generation. |
| `clone_qc.allele_frequency_cutoff` | 1e-5 | Strict upper bound on bank frequency. Also sets the probability cutoff for joint integration. |
| `integration.max_sample_count` | 3 | Allow the allele in at most this many bank samples during integration. The single-locus frequency filter is independent of this limit. |
| `integration.allele_count_cutoff` | 4 | Exclude joint clones with this many distinct alleles or more. MosaicLineage also uses the value to limit links through promiscuous alleles. |
| `integration.iterations` | 1 | Total integration rounds. Each additional round processes only assignments rejected in the previous round. |
| `output.export_anndata` | true | Export spatial RNA and clone calls at the end of a complete cell-level run. |
| `output.keep_intermediate` | true | Set false to remove the processed loci's work directories after a successful `run`. Individual stage commands retain work files. |
| `output.save_figures` | true | Save QC and locus overlap plots. BSTMatrix generates its own diagnostic files independently. |
| `output.figure_format` | pdf | Matplotlib file extension, such as `pdf`, `png` or `svg`. |

## Spatial calibration

| Key | Default | Meaning |
| --- | --- | --- |
| `spatial.um_per_pixel` | 1.0 | Micrometers per pixel in the original image. Set the measured value before interpreting physical distances. |
| `spatial.sample_um_per_pixel` | `{L0927_Brain: 0.34}` | Slide-specific values take precedence. For this slide, 11.9 µm divided by 35 pixels gives 0.34 µm per pixel. Set to `{}` to use the default for every slide. |
| `spatial.hires_max_size` | 4000 | Maximum long edge of the embedded high-resolution image in pixels. Use `null` to embed the original RGB image at full resolution. |
| `spatial.lowres_max_size` | 1000 | Maximum long edge of the preview image in pixels. |
| `spatial.marker_diameter_px` | 35 | Plotting diameter in original pixels. This setting affects marker size only. |

## Repeating an analysis

An individual command reads the preceding stage's files. It does not track parameter changes. For a changed barcode cutoff, rerun `barcode-qc`, `matrix`, `clone-qc` and `integrate`. For a changed integration limit, rerun `integrate`. Run `export` after updating clone tables, RNA input or spatial settings to refresh the H5AD file. When removing loci or matrix levels, start in a new output directory so that old files are kept separate.
