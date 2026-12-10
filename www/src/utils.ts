import {RootState} from "@/store/state";

/** Browser-reported logical worker ceiling, with a fallback for unavailable values. */
export const getMaxWorkerThreads = (): number => {
    const detected = typeof navigator === "undefined" ? undefined : navigator.hardwareConcurrency;
    if (typeof detected !== "number" || !Number.isFinite(detected) || detected < 1) return 12;
    return Math.max(1, Math.floor(detected));
};

/** Keep requested pool sizes within the browser-reported per-workflow ceiling. */
export const clampWorkerCount = (requested: number, maximum = getMaxWorkerThreads()): number => {
    const normalized = Number.isFinite(requested) ? Math.floor(requested) : 1;
    return Math.max(1, Math.min(maximum, normalized));
};

/** Alignment reserves one worker for distance, matrix, and tree processing. */
export const getMaxAlignmentExtractionWorkers = (): number =>
    Math.max(1, getMaxWorkerThreads() - 1);

export const emptyState = (): RootState => ({
    wasmRuntimeStatus: {},
    readsFileNames: null,
    errors: "",
    errorMessage: "",
    min_count: 0,
    refSet: null,

    readsPreprocessing: {
        nKmers: null,
        histo: [],
        used_min_count: null,
    },

    allResults: {
        nContigs: null,
        fastaGz: null,
        dotGz: null,
        gfaGz: null,
        gfa2Gz: null,
    },

    allResults_ska: {
        mapResults: {},
        mapping_vcf: "",
        alignResults: {},
        ref: [],
        mappingError: null,
        error: null,
        clusterResults: null,
        transmissionGraph: null,
    },

    allResults_sketchlib: {
        results: {},
        error: null,
    },

    allResults_orphos: {
        results: {},
        error: null,
    },

    allResults_deacon: {
        indexFileName: null,
        indexInfo: null,
        indexLoaded: false,
        isLoadingIndex: false,
        results: {},
        error: null,
    },

    allResults_amr: {
        indexFileName: null,
        indexInfo: null,
        indexLoaded: false,
        isLoadingIndex: false,
        result: null,
        error: null,
    },

    allResults_esm: {
        modelFileName: null,
        modelInfo: null,
        modelLoaded: false,
        isLoadingModel: false,
        modelLoadStage: '',
        backend: null,
        backendFallbackReason: null,
        gpuEvent: null,
        result: null,
        error: null,
    },

    esmRetry: {file: null, sampleName: ''},

    gpuAdapters: [],

    transmissionStandalone: {
        tree: null,
        treeError: null,
        requestId: null,
        stage: null,
        clusterResults: null,
        transmissionGraph: null,
        distancesCapped: false,
        error: null,
    },

    workerState: {
        worker: null,
        worker_ska_mapping: null,
        worker_ska_alignment: null,
        worker_ska_transmission: null,
        worker_deacon: null,
        workers_sketchlib: [],
        workers_orphos: [],
        workers_amr: [],
        workers_esm: [],
    },

    processingState: {
        isPreprocessing: false,
        isAssembling: false,
        isIndexingRef: false,
        isMapping: false,
        isMappingFiles: new Set<string>(),
        isAligning: false,
            isObtainingAlignment: false,
        alignmentLog: [],
        isIdentifying: false,
        isIdentifyingFiles: new Set<string>(),
        assemblyState: '',
        multikLadder: [],
        multikStep: null,
        isCallingGenes: false,
        isCallingGenesFiles: new Set<string>(),
        geneCallingStep: '',
        geneCallingProgressTotal: 0,
        isFilteringDeacon: false,
        isFilteringDeaconFiles: new Set<string>(),
        isDetectingAmr: false,
        isDetectingAmrFiles: new Set<string>(),
        isClustering: false,
        isTransmissionStandaloneClustering: false,
        isEmbedding: false,
        isEmbeddingFiles: new Set<string>(),
        embeddingDone: 0,
        embeddingTotal: 0,
    },

    uploads: {
        assembly: [],
        mapping: [],
        alignment: [],
        transmission: null,
        taxonomicId: [],
        geneCalling: [],
        hostDepletion: [],
        amr: [],
        embeddings: [],
    },
});

/** House-style duration label, e.g. "8.2 s" (same idiom as the protein-embeddings summary). */
export const formatDuration = (ms: number): string => (ms / 1000).toFixed(1) + " s";

/** House-style memory label, e.g. "512 MB" or "2.10 GB". */
export const formatBytes = (bytes: number): string =>
    bytes >= 1024 * 1024 * 1024
        ? (bytes / (1024 * 1024 * 1024)).toFixed(2) + " GB"
        : Math.round(bytes / (1024 * 1024)) + " MB";

export const fastaExtensionsList = ["fa", "fna", "fasta", "fas"];
export const fastqExtensionsList = ["fq", "fnq", "fastq"];

export const fastaExtensionsWithDotAndCompressList = fastaExtensionsList.map(x => "." + x).concat(fastaExtensionsList.map(x => "." + x + ".gz"));
export const fastqExtensionsWithDotAndCompressList = fastqExtensionsList.map(x => "." + x).concat(fastqExtensionsList.map(x => "." + x + ".gz"));
export const fastxExtensionsWithDotAndCompressList = fastaExtensionsWithDotAndCompressList.concat(fastqExtensionsWithDotAndCompressList);

// Protein FASTA. `.faa` and `.pep` are protein-specific; `.fa`/`.fasta`/`.fas` are shared
// with nucleotide FASTA, so they are accepted here too and validated by content instead.
export const proteinFastaExtensionsList = ["faa", "fa", "fasta", "fas", "pep"];
export const proteinFastaExtensionsWithDotAndCompressList = proteinFastaExtensionsList.map(x => "." + x).concat(proteinFastaExtensionsList.map(x => "." + x + ".gz"));
export const proteinFastaExtensionsReg = "\\.(?:" + proteinFastaExtensionsList.join("|") + ")(?:\\.gz)?";
export const regExpForAnyProteinFasta = new RegExp(proteinFastaExtensionsReg + "$", "i");

export const fastaExtensionsReg = "\\.(?:" + fastaExtensionsList.join("|") + ")(?:\\.gz)?";
export const fastqExtensionsReg = "\\.(?:" + fastqExtensionsList.join("|") + ")(?:\\.gz)?";
export const fastxExtensionsReg = "\\.(?:" + fastaExtensionsList.concat(fastqExtensionsList).join("|") + ")(?:\\.gz)?";

// Extensions are matched in any letter case, as the drop zones and the Rust readers do.
export const regExpForAnyFastx = new RegExp(fastxExtensionsReg + "$", "i");
export const regExpForAnyFasta = new RegExp(fastaExtensionsReg + "$", "i");
// A FASTQ file name's stem, before its extension and optional `.gz`; the extension's case is ignored.
const regExpFastqStem = new RegExp("^(.*)" + fastqExtensionsReg + "$", "i");

/** Mate information from a FASTQ file name: a key both mates share, the mate number, and the
 *  sample name without the mate marker or the extension. Recognises `_R1`/`_R2`, optionally
 *  followed by an Illumina chunk such as `_001`, and a final `_1`/`_2`, `.1`/`.2` or `-1`/`-2`:
 *  the rules of ska's `fastq_pair_info` (rust/ska.rust/src/wasm/input_files.rs), so every tab pairs
 *  reads the same way. Keep the two in step. */
export const fastqMateInfo = (fileName: string): { key: string, mate: 1 | 2, sampleName: string } | null => {
    const stem = regExpFastqStem.exec(fileName)?.[1];
    if (stem === undefined) return null;
    const isDelimiter = (c: string) => c === "_" || c === "." || c === "-";
    const mateOf = (c: string | undefined): 1 | 2 | null => (c === "1" ? 1 : c === "2" ? 2 : null);
    // [marker start, index of the mate digit, marker end, mate]
    let marker: [number, number, number, 1 | 2] | null = null;
    for (let i = 1; i < stem.length - 1; i++) {
        const mate = mateOf(stem[i + 1]);
        if (stem[i] === "R" && isDelimiter(stem[i - 1]) && mate !== null && /^(?:_\d+)?$/.test(stem.slice(i + 2))) {
            marker = [i - 1, i + 1, i + 2, mate];
        }
    }
    const last = stem.length - 1;
    const lastMate = mateOf(stem[last]);
    if (marker === null && last >= 1 && lastMate !== null && isDelimiter(stem[last - 1])) {
        marker = [last - 1, last, last + 1, lastMate];
    }
    if (marker === null) return null;
    const [start, digit, end, mate] = marker;
    return {
        key: stem.slice(0, digit) + "X" + stem.slice(digit + 1),
        mate,
        sampleName: stem.slice(0, start) + stem.slice(end),
    };
};

/** Groups uploaded files into samples, in upload order, as index lists into `files`: each file
 *  alone, except FASTQ mates (see `fastqMateInfo`), which are paired with mate 1 first. A file
 *  uploaded twice is processed once. */
export const getFilesToProcess = (files: Array<File>): number[][] => {
    const mates = files.map((file) => fastqMateInfo(file.name));
    const used = files.map((file, i) => files.findIndex((other) => other.name === file.name) < i);
    const samples: number[][] = [];
    files.forEach((_file, i) => {
        if (used[i]) return;
        used[i] = true;
        const info = mates[i];
        const j = info === null ? -1 : mates.findIndex((other, k) =>
            !used[k] && other !== null && other.key === info.key && other.mate !== info.mate);
        if (info === null || j === -1) {
            samples.push([i]);
            return;
        }
        used[j] = true;
        samples.push(info.mate === 1 ? [i, j] : [j, i]);
    });
    return samples;
};

/** A sample's name from its `getFilesToProcess` index list: the mates' shared name, or the single
 *  file's name without its FASTA/FASTQ extension. */
export const sampleNameOf = (files: Array<File>, sample: number[]): string => {
    const name = files[sample[0]].name;
    const pair = sample.length > 1 ? fastqMateInfo(name) : null;
    return pair ? pair.sampleName : name.replace(regExpForAnyFastx, "");
};
