# From read pairs to joint clone assignments

## Spatial and lineage barcodes

Cutadapt trims the 3′ and 5′ primer fragments on read 2 in separate passes. Both fragments must match. The Rust decoder matches the three V2 spatial barcode segments in read 1, using linker positions and the V2 reference sequences. It uses 8-mer seeds to rescue damaged segments, resolves A/B variants and corrects UMIs within each spatial barcode. Trimmed mates must have matching identifiers and equal record counts.

The decoder retains compact assignments in memory and reads R2 once. It writes a read-length histogram over all trimmed reads and a molecule table grouped by spatial barcode, corrected UMI and R2 sequence. The following Python filters operate on this table.

1. **Read support.** Discard each raw sequence supported by fewer than two reads within its group.
2. **Sequencing errors.** Group sequences by spot, UMI and sequence length. Apply directional clustering with UMI-tools. Use a minimum distance of one base and otherwise round up 2% of the sequence length. Sum reads for each cluster under its most abundant sequence.
3. **Competing products.** Divide a corrected sequence's support by the total remaining reads for its spot and UMI across all lengths. Keep fractions of at least 0.8.
4. **Carryover.** Calculate reads per distinct UMI within each spot after the fraction filter. Keep spots with a ratio of at least 10 and individual corrected molecules supported by at least 10 reads.

The two read thresholds act at different times. For example, two raw sequences supported by eight and three reads can form a corrected molecule supported by eleven reads. Applying the final threshold first would lose both sequences.

## Annotation and spatial aggregation

darlin-core annotates distinct corrected sequences against Col1a1 (CA), Rosa (RA) or Tigre (TA). The Rust mapper decodes the 18 optical cycles in `HE.txt` using the local reference index. A read's spatial tag is distinct from the physical Level 1 spot. Exact matches, one-cycle candidate expansions, UMI outlier rejection and local UMI evidence resolve the tag to a block and a position within the block. Each locus has its own candidate set. Unresolved assignments are excluded from the matrix.

Level 1 traverses the hexagonal grid in breadth-first order, including the gap between blocks. Each mapped filtered molecule adds one UMI to its spot and lineage sequence. The number of supporting reads does not weight this count. Spot IDs use zero-based `L1_` suffixes. Matrix Market indices start at one. Segmentation rows map these spot IDs to cells in first appearance order. A spot assigned to several cells contributes its full count to each, so the cell total can exceed the spot total. Unassigned spots contribute only to the spot matrix. All segmented cells and all corrected features remain in the output, including those with zero counts.

## Cell-level filters

For each locus, count the cells with at least one nonzero entry before dropping sequences without an annotation. Within each cell, compute UMI fractions over the annotated sequence entries. Sequences sharing an allele remain separate for this comparison.

- **Dominant.** The top entry has strictly more UMIs than the runner-up. A single entry wins. Equal leaders leave the cell without a dominant call.
- **Edited.** The annotation differs from the empty mutation list `[]`.
- **Rare.** The reference bank frequency is strictly below the configured threshold. The frequency and sample count are both zero for an allele absent from the bank.

A retained call passes all three tests. Group these calls by allele to produce each locus's input to MosaicLineage.

## Joint clone assignment

MosaicLineage expands each allele's cell list, builds per-cell combinations and links compatible combinations through rare alleles. The bank sample-count limit is inclusive. The workflow converts it to the exclusive bound expected by MosaicLineage. Clones with four or more distinct alleles are excluded by default. Additional rounds, when requested, process the excluded assignments.

The overlap plots answer a separate question. Before filtering, sets contain cells with a dominant call at each locus. After filtering, a cell qualifies through any one locus that passes all criteria including bank sample count. The plots then show each dominant locus observed in those cells. Consequently, the CA circle can include a cell selected through RA even when its CA allele is common.

## L0927_Brain reference

These counts come from the two analysis notebooks with the default configuration. Each row applies one additional filter.

| Cells | CA | RA | TA |
| --- | ---: | ---: | ---: |
| Nonzero matrix entry | 3,827 | 35,177 | 37,735 |
| Annotated | 3,814 | 35,109 | 37,197 |
| Dominant | 3,668 | 27,148 | 28,508 |
| Edited | 3,660 | 26,925 | 27,916 |
| Rare | 2,649 | 19,800 | 18,916 |

The retained calls comprise 1,563, 7,492 and 5,931 distinct alleles at CA, RA and TA, respectively. The three loci contribute 41,365 observations to integration. After the joint allele-count filter, 39,022 observations cover 31,808 cells and 13,599 joint clones.
