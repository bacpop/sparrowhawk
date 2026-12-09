# AMR detection

AMR detection finds antimicrobial resistance (AMR), stress-response and virulence genes in an assembled bacterial genome, by k-mer matching against a bundled index of the NCBI [AMRFinderPlus](https://github.com/ncbi/amr) database. It uses [sparrowhawk-amr](https://github.com/bacpop/sparrowhawk-amr).

## General considerations
- The input is one assembled genome in FASTA format (`.fa`, `.fna`, `.fasta`, or `.fas`, gzipped or not).
- The bundled index is AMRFinderPlus version 2026-05-15.1, with k = 23, covering AMR, stress and virulence genes. It is loaded from the site, so nothing is uploaded.
- Hits are reported either as exact genes or as collapsed gene groups (families or hierarchy nodes), with the fraction of diagnostic k-mers found, and can be downloaded as TSV.
- Point mutations are not detected.
- Genes called in the Gene calling tab are screened with the same index.

## Parameters
The values in brackets are the default ones:
- **Minimum exact-gene fraction** \[0.30\]: real 0–1; the minimum fraction of a gene's diagnostic k-mers that must be found for it to be reported as that exact gene.
- **Minimum gene-group fraction** \[0.10\]: real 0–1; the same, for reporting a collapsed gene group or hierarchy unit.
