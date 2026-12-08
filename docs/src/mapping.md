# Mapping

Mapping is often used as an alternative way of reconstructing a genome from sequencing raw data, instead of trying to re-assemble it from scratch. Sparrowhawk offers this service through [ska.rust](https://github.com/bacpop/ska.rust) ([paper](https://genome.cshlp.org/content/34/10/1661.abstract)): a toolkit for prokaryotic (and other haploid and small genome beings) sequence analysis with split kmers.

## General considerations

- After processing, the mapped sequences are displayed in an interactive [MSEABOARD](https://github.com/lucanest/mseaboard) sequence viewer directly in the browser. You can download the mapping alignment (`alignment.aln`, in FASTA format) and the variants of every mapped sample (`mapping.vcf`).
- Mapping, alignment, and transmission clustering run as 64-bit WebAssembly in browsers that support it, which lets them use up to 16 GiB of memory. Other browsers fall back to the 32-bit build, limited to 4 GiB, and the page warns when this happens.

## Parameters
The values in brackets are the default ones:
- **k** \[31\]: controls the size of subsequences used in the algorithm. It is an odd integer from 5 up to 63; values of about 17 or more are recommended.
- **Proportion of reads** \[1.0\]: a real number between 0 and 1 that allows you to choose, when you upload reads, what fraction of those you want to sample (if you want to do so).
- **Minimum read quality** \[20\]: integer 0–33; filters nucleotides whose quality score is not above this value.
- **Min counts for k-mer filtering (reads only)** \[5 with reads, 0 with FASTA only\]: with reads, only split k-mers seen at least this many times are kept; 0 or 1 keeps them all. An integer from 0 to 30.
- **Quality filter type** \[All bases\]: dropdown; "No filter" / "Middle base" (only the central split-kmer base) / "All bases" (any base in the k-mer).
- **Use canonical k-mers** \[true\]: accounts for both strand orientations; recommended when using raw reads. Can only be set before uploading any file.
- **Mask ambiguous bases** \[false\]: replaces ambiguous bases in the output with `N`. Can only be set before uploading any file.
- **Mask repeats** \[false\]: masks repeated regions in the output with `N`. Can only be set before uploading any file.

## Example

The following data can be used to try out the mapper:

- Species: *Mycobacterium tuberculosis*
- Reference genome: [GCA_000195955.2](https://www.ebi.ac.uk/ena/browser/api/fasta/GCA_000195955.2?download=true&gzip=true) (FASTA, gzipped)
- Reads to map (SRR30941327): [forward](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR309/027/SRR30941327/SRR30941327_1.fastq.gz) and [reverse](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR309/027/SRR30941327/SRR30941327_2.fastq.gz)
