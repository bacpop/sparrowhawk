# Transmission

Transmission clustering groups samples that are close enough, in SNP distance, to be putatively linked by recent transmission. Sparrowhawk computes it with [ska.rust](https://github.com/bacpop/ska.rust) ([paper](https://genome.cshlp.org/content/34/10/1661.abstract)), from an alignment made elsewhere or in the Alignment tab.

## General considerations
- The input is one aligned FASTA file, plain or gzipped (`.fa`, `.fasta`, `.fas`, `.fna`, or `.aln`, when the content is FASTA), such as the alignment downloaded from the Alignment tab. If that was saved in several parts, join them into one file first.
- SNP distances are computed from the aligned columns: positions with gaps, Ns, or ambiguity codes in either sample are skipped, and U is treated as T.
- Two samples are linked when their SNP distance is at or below the threshold, and clusters are the groups of linked samples (single linkage). Two samples in one cluster can therefore be further apart than the threshold.
- The results are an interactive transmission graph, a cluster table you can download as TSV (`transmission_clusters.tsv`), and a neighbour-joining tree from the same distances.
- Transmission clustering can also run in the Alignment tab, on the alignment built there.
- It runs as 64-bit WebAssembly in browsers that support it (up to 16 GiB of memory), and falls back to the 32-bit build, limited to 4 GiB, elsewhere.

## Parameters
The values in brackets are the default ones:
- **SNP threshold** \[20\]: integer 1–1000; the largest SNP distance at which two samples are linked.
- **Metadata** \[none\]: an optional CSV with `ID`, `date` (yyyy-mm-dd), and `location` columns. IDs are matched to sample names, ignoring sequence file extensions. Dates add timelines.
- **Enable location matching** \[false\]: with metadata, also splits clusters by location.
