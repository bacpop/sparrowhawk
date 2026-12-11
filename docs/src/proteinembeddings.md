# Protein embeddings

Protein embeddings are fixed-length numerical vectors, produced by a protein language model, that capture something of a protein's biochemistry and likely structure. Proteins with similar embeddings tend to be functionally or structurally related, even when their sequences have diverged past the point where alignment is informative. Sparrowhawk computes them with [ESM-2 (8M)](https://huggingface.co/facebook/esm2_t6_8M_UR50D) ([repository](https://github.com/facebookresearch/esm), [paper](https://www.science.org/doi/10.1126/science.ade2574)), the smallest of the ESM-2 family, run in the browser with [Burn](https://github.com/tracel-ai/burn).

## General considerations
- The input is one protein FASTA file, gzipped or not.
- Each protein gets one 320-dimensional vector, averaged over its residues, downloadable as TSV.
- Proteins longer than 1,022 residues (the model's limit) are truncated to their first 1,022 residues, and flagged in the table and the TSV.
- Each protein is also placed on a two-dimensional map, coloured by length, by a small network trained offline to reproduce a UMAP layout. Read it only as "these proteins are near those": the distance between groups, and how tight or large a group looks, carry no meaning.
- Behind your proteins, the map shows 10,000 reviewed proteins sampled at random from SwissProt, placed by the same model and coloured by enzyme class (the first digit of their EC number). Hover over one to see its accession, name, organism, and EC number; click a class in the legend to hide it.
- The first use downloads the embedding engine (about 11 MB) and the model (about 14 MB).

## Parameters
The values in brackets are the default ones:
- **GPU acceleration** \[false\]: runs the model on your GPU through WebGPU, when the browser exposes it. Whether this is faster depends on the browser, operating system, and hardware; results agree with the CPU's up to tiny floating-point differences.
- **Automatic device selection** \[true\]: asks the browser for its high-performance GPU. Unticked, you choose between the high-performance and the low-power GPU the browser reports; those are the only two choices a page has.
- **GPU tasks per submission** \[32\]: 1 to 256, in doubling steps; how many pieces of GPU work are queued into one submission. The best value depends on the browser. Changing it reloads the model.

## Example
- *Mycoplasmoides genitalium* G37 reference proteome (483 proteins): [UP000000807_243273.fasta.gz](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Bacteria/UP000000807/UP000000807_243273.fasta.gz)
- *Escherichia coli* K-12 reference proteome (about 4,400 proteins, slower): [UP000000625_83333.fasta.gz](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Bacteria/UP000000625/UP000000625_83333.fasta.gz)
