<template>
  <div class="w-1/3 max-w-[350px]">
    <h1 class="text-2xl font-medium mb-4">
      FAQ
    </h1>
  </div>
  <div class="max-w-3/4">
    <h3 class="mt-2 mb-2 font-medium">
      Where is the full documentation?
    </h3>
    <p class="text-sm">
        <a target="_blank" href="https://sparrowhawk-docs.bacpop.org/" class="text-blue-500 underline">https://sparrowhawk-docs.bacpop.org/</a>
    </p>
    <h3 class="mt-2 mb-2 font-medium">
      Who is this website for?
    </h3>
    <p class="text-sm">
      Anyone with whole genome sequence data of bacteria who wishes to do genome assembly, sequence mapping and
      alignment, transmission and population clustering, taxonomic identification, gene calling, host read depletion, AMR
      gene detection, or protein embedding from their Internet browser (or our desktop program), without installing
      anything in their computer
      nor using command line software. It is also useful for sensitive data analysis, as everything is run locally and
      nothing leaves your computer. This also makes it applicable for low resource contexts, such as having a bad
      Internet connection, or even not having a laptop at your disposal, as this website can be run in your
      smartphone/tablet browser!
    </p>

    <h3 class="mt-2 mb-2 font-medium">
      What can I do in the "Assembly" tab?
    </h3>
    <p class="text-sm">
      Here you can perform genome assembly of short read sequencing data. You will need your sequencing read files (in
      FASTQ format, compressed or not), that can be single files or paired-end ones (keep in mind that these tools were
      designed for bacterial genomes: the assembler can use up to 16 GiB of memory in browsers with 64-bit WebAssembly, and 4 GiB in others, so large read files might not work!). You can then "upload" them (though actually
      you are just loading them into your computer's memory), starting the assembly process. At the end, you can
      "download" (from memory) the final contigs as gzipped FASTA, as well as the intermediate de Bruijn graph in
      different gzipped formats (DOT, GFA, and GFA2). You can check the documentation for more information on what the different parameters do.
    </p>

    <h3 class="mt-2 mb-2 font-medium">
      What can I do in the "Mapping" tab?
    </h3>
    <p class="text-sm">
      Here you can map a sequence (reads or assemblies) or more to a reference one, normally a reference assembly. This algorithm only works if the genomes are closely related (within-species distances). You
      will need first your reference sequence (in FASTA format, can be compressed), that you can "upload" (load in
      memory) and afterwards you will need to do the same with the sequence(s) you want to map. At the end you can
      download the mapping alignment as a FASTA file and the variants as a VCF file, and also see the alignment with a viewer below. You can check the
      documentation for more information on what the different parameters do.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Alignment" tab?</h3>
    <p class="text-sm">
      Here you can align three or more sequences (reads or assemblies) between themselves. This algorithm only works if the genomes are closely related (within-species distances). After "uploading" (loading
      into memory) them, and after they are processed, you will see a quick phylogenetic tree built from their
      differences. Take into account that the underlying software, ska.rust, is designed to work with small taxonomic
      distances (inside a species), so inputting sequences genomically very different might make the web show absurd
      phylogenetic trees. You can check the documentation for more information on what the different parameters do and
      how this works.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Transmission" tab?</h3>
    <p class="text-sm">
      Here you can create putative transmission clusters from an aligned FASTA file (plain or gzipped): samples whose SNP
      distance is at or below a set threshold are linked, and linked samples form clusters (single linkage). If dates
      are provided a timeline plot will be produced. This can also be run as a secondary analysis following alignment.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Clustering" tab?</h3>
    <p class="text-sm">
      Here you can create two-dimensional embeddings (scatter plots) which are designed to cluster genetically
      related samples next to one another. This uses the stochastic cluster embedding / mandrake algorithm, and
      can be run from sequence alignments, accessory presence/absence matrices, or sketch databases (from sketchlib.rust).
      You can download the final embedding, and also have HDBSCAN run to find clusters in the embedding space. An animation
      of the embedding is shown as it is calculated.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Taxonomic ID" tab?</h3>
    <p class="text-sm">
      Here you can identify the species of bacterial genomic sequences: reads in FASTQ format (an R1/R2 pair of
      files is analysed as one sample) or assemblies in FASTA format, gzipped or not. Just
      "upload" (load into memory) your files, and for each sample you will obtain the references from the three
      best-matching ranks of the index, each with its estimated average nucleotide identity (ANI); references tied at a
      rank are all shown. You can download the results in TSV format. For analysing several files, you can increase the
      number of workers, as multi-file processing is parallelised. You can check the documentation for more information on
      how this works.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Gene calling" tab?</h3>
    <p class="text-sm">
      Here you can call genes from any bacterial genomic sequences in FASTA format. For that, you just need to "upload" (load into memory) your sequence files, and you will obtain a GFF file to download. We have also included a genome viewer so that you 
      will be able to see your recently called genes. Called genes are also screened for AMR genes, which are annotated in the GFF and downloadable as a table. You can analyse simultaneously multiple files, and download in bulk the results.
      This algorithm is parallelised when you analyse more than one file, you can set the amount of parallel threads in the arguments. You can check the documentation for more information on how this works.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Host depletion" tab?</h3>
    <p class="text-sm">
      Here you can either filter out or select reads (or sequences in general) that match an index. This is particularly useful when dealing with human bacterial samples, which might be contaminated with host DNA that you usually want to remove as much as you can, for data protection and privacy reasons.
      To use this, first upload a Deacon index (.idx). There is one example provided in the "How to use Host depletion" block that is a human read index. You can create your own using Deacon. Afterwards, you can upload your FASTQ or FASTA files, gzipped or not (FASTQ R1/R2 pairs are filtered pair by pair), by drag and drop or selecting them manually. You can process multiple samples sequentially (this is not parallelised). At the end, all the results will be available for download individually or in bulk as .zip or .tar.gz files. You can check the documentation for more information on how this works.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "AMR detection" tab?</h3>
    <p class="text-sm">
      Here you can scan one assembled bacterial genome (FASTA, gzipped or not) for antimicrobial resistance, stress-response and virulence genes, by k-mer matching against a bundled index of the NCBI AMRFinderPlus database. Hits are reported as exact genes or broader gene groups, with the fraction of diagnostic k-mers found, and can be downloaded as a TSV. Point mutations are not detected. Genes called in the "Gene calling" tab are screened with the same index. You can check the documentation for more information on how this works.
    </p>

    <h3 class="mt-2 mb-2 font-medium">What can I do in the "Embed proteins" tab?</h3>
    <p class="text-sm">
      Here you can turn protein sequences into embeddings: fixed-length numerical vectors produced by a protein language model, which capture something of a protein's biochemistry and likely structure. Proteins that are functionally or structurally related tend to have similar embeddings even when their sequences have diverged too far for alignment to help, which makes them a useful starting point for clustering, similarity search, or visualisation.
      Just "upload" (load into memory) a protein FASTA file and each sequence is passed through ESM-2 (8M), the smallest ESM-2 model, running entirely in your browser. You get one 320-dimensional vector per protein, averaged over its residues, downloadable as a TSV. The first use downloads the embedding engine (about 11 MB) and the model (about 14 MB). It runs on your CPU by default; if your browser exposes WebGPU, you can switch on GPU acceleration, which may be faster depending on your browser, operating system and hardware. Each protein is also placed on a two-dimensional map, coloured by length. You can check the documentation for more information on how this works.
    </p>

    <h3 class="mt-2 mb-2 font-medium">Where can I find information on what parameters to use?</h3>
    <p class="text-sm">
      You can hover over the parameters and get a small description of each one.
    </p>

    <h3 class="mt-2 mb-2 font-medium">
      How do I add tools or develop my own WASM applications with Sparrowhawk?
    </h3>
    <p class="text-sm">
        More information is at <a class="text-blue-500 underline" target="_blank" href="https://sparrowhawk-docs.bacpop.org/wasm_guide/">https://sparrowhawk-docs.bacpop.org/wasm_guide</a>
    </p>

    <h3 class="mt-2 mb-2 font-medium">Where can I find the code and references for each method?</h3>
    <p class="text-sm">
      All the code is fully open-source and you can access it on the following public repositories:
    </p>
    <ul class="">
      <li class="text-sm list-disc ml-5">
        Underlying assembly code: sparrowhawk-asm. <a target="_blank" href="https://github.com/bacpop/sparrowhawk-asm" class="text-blue-500 underline">Link to repository</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Underlying mapping and alignment code: ska.rust. <a target="_blank" href="https://github.com/bacpop/ska.rust" class="text-blue-500 underline">Link to repository</a>. 
        <a target="_blank" href="https://genome.cshlp.org/content/34/10/1661.abstract" class="text-blue-500 underline">Link to paper</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        MSA viewer: MSEABOARD. <a target="_blank" href="https://github.com/lucanest/mseaboard"
                                 class="text-blue-500 underline">Link to repository</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Phylogenetic tree viewer: Taxonium. <a target="_blank" href="https://github.com/theosanderson/taxonium"
                                 class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://elifesciences.org/articles/82392" class="text-blue-500 underline">Link to paper</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Underlying taxonomic identification code: sketchlib.rust. <a target="_blank" href="https://github.com/bacpop/sketchlib.rust"
                                                     class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://doi.org/10.1098/rstb.2021.0237" class="text-blue-500 underline">Link to related paper where the methodology is detailed</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Cluster information for taxonomic identification extracted with Gemsparcl. <a target="_blank" href="https://www.biorxiv.org/content/10.64898/2025.12.30.695181" class="text-blue-500 underline">Link to preprint</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Data use to create reference index for taxonomic identification: All The Bacteria (AtB) dataset. <a target="_blank" href="https://allthebacteria.org/" class="text-blue-500 underline">Link to website</a>. <a target="_blank" href="https://github.com/AllTheBacteria/AllTheBacteria" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://www.biorxiv.org/content/10.1101/2024.03.08.584059" class="text-blue-500 underline">Link to preprint</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Underlying gene calling code: Orphos, a Prodigal Rust port. <a target="_blank" href="https://github.com/FullHuman/orphos" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://github.com/hyattpd/Prodigal" class="text-blue-500 underline">Link to Prodigal's repository</a>. <a target="_blank" href="https://doi.org/10.1186/1471-2105-11-119" class="text-blue-500 underline">Link to Prodigal's paper</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Underlying AMR detection code: sparrowhawk-amr, using the NCBI AMRFinderPlus database. <a target="_blank" href="https://github.com/bacpop/sparrowhawk-amr" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://github.com/ncbi/amr" class="text-blue-500 underline">Link to AMRFinderPlus</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Protein embedding model: ESM-2. <a target="_blank" href="https://huggingface.co/facebook/esm2_t6_8M_UR50D" class="text-blue-500 underline">Link to model</a>. <a target="_blank" href="https://github.com/facebookresearch/esm" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://www.science.org/doi/10.1126/science.ade2574" class="text-blue-500 underline">Link to paper</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Deep-learning framework running the embedding model in the browser: Burn. <a target="_blank" href="https://github.com/tracel-ai/burn" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://github.com/tracel-ai/burn-onnx" class="text-blue-500 underline">Link to its ONNX importer</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Underlying host depletion code: Deacon. <a target="_blank" href="https://github.com/bede/deacon" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://doi.org/10.1101/2025.06.09.658732" class="text-blue-500 underline">Link to preprint</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Underlying clustering code: mandrake. <a target="_blank" href="https://github.com/bacpop/mandrake.rust" class="text-blue-500 underline">Link to repository</a>. <a target="_blank" href="https://doi.org/10.1098/rstb.2021.0237" class="text-blue-500 underline">Link to paper</a>.
      </li>
      <li class="text-sm list-disc ml-5">
        Website: <a target="_blank" href="https://github.com/bacpop/sparrowhawk" class="text-blue-500 underline">link to repository</a>.
      </li>
    </ul>
  </div>
</template>
<script setup lang="ts">
</script>