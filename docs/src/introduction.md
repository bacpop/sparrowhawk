# Introduction

**Sparrowhawk** is a web platform (also available as a desktop program) for doing basic bioinformatic analyses on bacterial genomes locally. It offers genome assembly, sequence mapping and alignment, transmission clustering, population clustering (mandrake embeddings), taxonomic identification, gene calling, host depletion, AMR gene detection, and protein embeddings.

You can see the different sections of this guide on the left, where each of the tabs/methodologies usage is detailed.


## Why use Sparrowhawk?
All analyses are run in your own system, with nothing being uploaded anywhere, nor a job running in a random foreign computing cluster: this makes Sparrowhawk ideal for resource-constrained setups (e.g. bad Internet connection), or for sensitive data studies. The methods are provided as web pages, being thus intuitive to be used, as well as available when you are using a tablet (or even a smartphone!). Sparrowhawk is also available as a desktop program for GNU/Linux, Windows, and macOS (Apple silicon), from the [releases page](https://github.com/bacpop/sparrowhawk/releases).


## Citation
If you use Sparrowhawk, please cite its preprint: Rodríguez-Bouza V, von Wachsmann JH, Constantinides B, Andréoletti A, Odih EE, Nesterenko L, Gupta V, Lees JA. Sparrowhawk: harnessing WebAssembly for private microbial genomics, and beyond. *bioRxiv* (2026). [doi:10.64898/2026.11.18.767565](https://doi.org/10.64898/2026.11.18.767565)


## Code repositories
All code used is open source and most of it has been developed inside the [bacterial population genomics group (bacpop)](https://www.bacpop.org) at [EMBL's European Bioinformatics Institute (EMBL-EBI)](https://www.ebi.ac.uk). The main code repositories are the following:

- **Assembly**: [github.com/bacpop/sparrowhawk-asm](https://github.com/bacpop/sparrowhawk-asm).
- **Mapping and alignment**: the software used is ska.rust, whose main repository is [github.com/bacpop/ska.rust](https://github.com/bacpop/ska.rust).
- **Transmission**: also ska.rust.
- **Taxonomic identification**: the software used is sketchlib.rust, whose main repository is [github.com/bacpop/sketchlib.rust](https://github.com/bacpop/sketchlib.rust).
- **Gene calling**: the software used is Orphos, a Rust port of [Prodigal](https://github.com/hyattpd/Prodigal), whose main repository is [github.com/FullHuman/orphos](https://github.com/FullHuman/orphos).
- **Host depletion**: the software used is Deacon, whose main repository is [github.com/bede/deacon](https://github.com/bede/deacon) ([preprint](https://doi.org/10.1101/2025.06.09.658732)).
- **Clustering**: mandrake, [github.com/bacpop/mandrake.rust](https://github.com/bacpop/mandrake.rust) ([paper](https://doi.org/10.1098/rstb.2021.0237)).
- **AMR detection**: sparrowhawk-amr, based on the NCBI AMRFinderPlus database, [github.com/bacpop/sparrowhawk-amr](https://github.com/bacpop/sparrowhawk-amr).
- **Protein embeddings**: the ESM-2 (8M) model ([github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)), run with Burn ([github.com/tracel-ai/burn](https://github.com/tracel-ai/burn)).
- **Website**: [github.com/bacpop/sparrowhawk](https://github.com/bacpop/sparrowhawk).

Developers who want to adapt their own tools to run in the browser should consult the [Developer guide](./wasm_guide.md).
