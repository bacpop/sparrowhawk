# Host depletion

Host depletion filters sequencing reads to remove (or isolate) reads that match a host genome index, retaining the reads of interest for downstream analysis. Sparrowhawk uses [Deacon](https://github.com/bede/deacon) ([preprint](https://doi.org/10.1101/2025.06.09.658732)) for this purpose.

## General considerations

- Requires uploading a pre-built Deacon index (`.idx` file) for the host genome of interest. The Deacon repository links pre-built indexes for common hosts (e.g. the human pangenome index `panhuman-1`).
- Accepts FASTQ or FASTA files (`.fq`, `.fastq`, `.fnq`, `.fa`, `.fasta`, `.fna`, or `.fas`, plain or gzipped), as single files or as R1/R2 FASTQ pairs, which are recognised by their names as in the other tabs. Gzip and the format are told from each file's content, not its name. The output keeps the input's format and is always gzip-compressed (`<sample>_filtered.fastq.gz`, or `<sample>_R1_filtered.fastq.gz` and `<sample>_R2_filtered.fastq.gz` for pairs; `.fasta.gz` for FASTA), also downloadable in bulk as `.zip` or `.tar.gz`.
- A read is classified as host-derived when the distinct minimisers it shares with the index reach both thresholds. Reads shorter than the index's k-mer length cannot be classified: they are kept in deplete mode and discarded otherwise.
- R1/R2 pairs are classified as pairs, counting the minimisers of both mates together, so both outputs keep the same pairs. The two files must hold the same number of reads.

## Parameters
The values in brackets are the default ones:
- **Deplete mode** \[enabled\]: when enabled, reads matching the host index are *removed* from the output. When disabled, matching reads are *kept* instead (useful for isolating host reads).
- **Absolute threshold** \[1\]: integer 1–50; minimum number of distinct minimisers (sampled k-mers) a read must share with the host index to be classified as host-derived.
- **Relative threshold** \[0.05\]: real 0–1; minimum proportion of a read's minimisers that must be shared with the host index (rounded, and at least one).

## Example

The following data can be used to try out host depletion:

- Human host index (pre-built, panhuman-1, k=31 w=61): [panhuman-1.k31w61.idx](https://objectstorage.uk-london-1.oraclecloud.com/n/lrbvkel2wjot/b/human-genome-bucket/o/deacon/3/panhuman-1.k31w61.idx)
- Reads to deplete: a small human respiratory tract metagenome, [SRR31126957_1.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR311/057/SRR31126957/SRR31126957_1.fastq.gz) and [SRR31126957_2.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR311/057/SRR31126957/SRR31126957_2.fastq.gz) (paired FASTQ, gzipped)
