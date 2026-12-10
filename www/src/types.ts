export type Dict<T> = Record<string, T>

export interface WasmRuntimeNotice {
    type: "wasm-runtime";
    moduleId: string;
    label: string;
    target: "wasm32" | "wasm64";
    fallbackReason?: string;
}

export interface WorkerState {
    worker: Worker | null;
    /** One ska worker per tab: they share no state, so each runs, fails, and is cleared alone. */
    worker_ska_mapping: Worker | null;
    worker_ska_alignment: Worker | null;
    worker_ska_transmission: Worker | null;
    worker_deacon: Worker | null;
    workers_sketchlib: Worker[];
    workers_orphos: Worker[];
    workers_amr: Worker[];
    workers_esm: Worker[];
}

/** Which tab a ska worker serves. */
export type SkaRole = "mapping" | "alignment" | "transmission";

export interface MappingUpload {
    name: string;
    type: "reference" | "query";
}

/** What each tab's drop zone received. File objects stay plain: Vue does not make them reactive. */
export interface Uploads {
    assembly: File[];
    mapping: MappingUpload[];
    alignment: string[];
    transmission: File | null;
    taxonomicId: string[];
    geneCalling: string[];
    hostDepletion: string[];
    amr: string[];
    embeddings: string[];
}

export interface AllResults {
    nContigs: number | null;
    fastaGz: Uint8Array | null;
    dotGz: Uint8Array | null;
    gfaGz: Uint8Array | null;
    gfa2Gz: Uint8Array | null;
    elapsedMs?: number;
    wasmMemoryBytes?: number;
}

export interface IsolateMapping {
    mapped: boolean
    nb_variants?: number | null
    coverage?: number | null
    mapped_sequences?: string[]
    mapping_vcf?: string
    elapsedMs?: number
    wasmMemoryBytes?: number
}

export interface TreeResult {
    names: string[];
    treeTipNames?: string[];
    newick: string;
}

export interface Alignment {
    aligned: boolean
    names?: string[]
    newick?: string
    treeTipNames?: string[]
    runId: number
    k: number
    rc: boolean
    alignmentAvailable: boolean
    alignmentFrozen: boolean
    alignmentExportComplete?: boolean
    invalidated: boolean
    alignmentDownloadError: string | null
    distances_csv_gzip: Uint8Array
    elapsedMs?: number
    wasmMemoryBytes?: number
}

export interface TransmissionGraphNode { id: string; cluster: number; }
export interface TransmissionGraphLink { source: string; target: string; snp_distance: number; }
export interface TransmissionGraphData {
    nodes: TransmissionGraphNode[];
    links: TransmissionGraphLink[];
}

export interface MetadataRow {
    id: string;
    date: string;
    location: string;
}

export interface TransmissionStandaloneResults {
    tree: TreeResult | null
    treeError: string | null
    requestId: number | null
    stage: "distances" | "clustering" | "tree" | null
    clusterResults: Dict<number> | null
    transmissionGraph: TransmissionGraphData | null
    distancesCapped: boolean
    error: string | null
    elapsedMs?: number
    wasmMemoryBytes?: number
}

export interface AllResultsSka {
    alignResults: Dict<Alignment>
    mapResults: Dict<IsolateMapping>
    mapping_vcf: string
    ref: string[]
    mappingError: string | null
    error: string | null
    clusterResults: Dict<number> | null
    transmissionGraph: TransmissionGraphData | null
}

export interface SampleIdentifyResult {
    idAni: number[]
    idRanks: number[]
    idSpecies: string[]
    idMetadata: string[]
}

export interface AllResultsSketchlib {
    results: Dict<SampleIdentifyResult>
    error: string | null
    elapsedMs?: number
    memoryByWorker?: Dict<number>
}

export interface GeneMetadata {
    contig: string;
    start: number;
    end: number;
    strand: string;
}

export type GeneMetadataMap = Record<string, GeneMetadata>

export interface GeneCallResult {
    fileName: string;
    outputFile: string;
    geneCount: number;
    sequenceCount: number;
    fastaBgz: Uint8Array<ArrayBuffer>;
    fastaFai: Uint8Array<ArrayBuffer>;
    fastaGzi: Uint8Array<ArrayBuffer>;
    gffBgz: Uint8Array<ArrayBuffer>;
    gffCsi: Uint8Array<ArrayBuffer>;
    geneMetadata: GeneMetadataMap;
    amrResult: AmrDetectionResult | null;
    amrHitCount: number;
    amrAnnotationTsv: string;
    amrError: string | null;
}

export interface AllResultsOrphos {
    results: Dict<GeneCallResult>;
    error: string | null
    elapsedMs?: number
    memoryByWorker?: Dict<number>
}

export interface DepletionResult {
    sampleName: string;
    totalReads: number;
    keptReads: number;
    removedReads: number;
    outputGzip: Uint8Array;
    outputGzip2: Uint8Array | null;  // null if single-end
    fastq: boolean;  // the input's format, which the output keeps
    elapsedMs?: number;
    wasmMemoryBytes?: number;
}

export interface AllResultsDeacon {
    indexFileName: string | null;
    indexInfo: string | null;
    indexLoaded: boolean;
    isLoadingIndex: boolean;
    results: Dict<DepletionResult>;
    error: string | null
}

export interface AmrDetectionHit {
    query_id: string;
    query_kind: string;
    unit_id: string;
    unit_label: string;
    gene_id: string | null;
    element_symbol: string | null;
    gene_symbol: string | null;
    allele_symbol: string | null;
    gene_group: string;
    hierarchy_node: string | null;
    class_name: string | null;
    subclass: string | null;
    type_name: string | null;
    subtype: string | null;
    member_count: number;
    start: number;
    end: number;
    call_stage: string;
    first_pass_distinct: number;
    first_pass_total: number;
    first_pass_diagnostic_total: number;
    first_pass_fraction: number;
    call_fraction: number;
    call_type: string;
}

export interface AmrDetectionResult {
    sample_name: string;
    database_version: string;
    query_kind: string;
    index_alphabet: string;
    index_k: number;
    hits: AmrDetectionHit[];
    gene_count: number;
    gene_group_count: number;
    elapsedMs?: number;  // added by the worker; not present in the Rust JSON
    wasmMemoryBytes?: number;  // added by the worker; not present in the Rust JSON
}

export interface AllResultsAmr {
    indexFileName: string | null;
    indexInfo: string | null;
    indexLoaded: boolean;
    isLoadingIndex: boolean;
    result: AmrDetectionResult | null;
    error: string | null
}

// Minimum info needed for retry embedding, if GPU fails
export interface EsmRetry {
    file: File | null;
    sampleName: string;
}

/** One WebGPU adapter as reported by `@/platform/gpu`. */
export interface GpuAdapterInfo {
    index: number;
    name: string;
    identified: boolean; // If we managed to identify fully it (might not be the case in Firefox)
}

/** ESM-2 embeddings for one protein FASTA. */
export interface ProteinEmbeddingResult {
    sampleName: string;
    ids: string[];
    lengths: number[]; // maximum of 1022 residues, these are truncated already
    truncated: boolean[];
    dim: number;
    nSequences: number;
    backend: string;
    elapsedMs: number;
    // For setting the batches for processing with GPU
    batchMin: number;
    batchMax: number;
    // Embeddings transferred
    vectors: Float32Array;
    // Coordinates
    coords: Float32Array;
}

export interface AllResultsEsm {
    modelFileName: string | null;
    modelInfo: string | null;
    modelLoaded: boolean;
    isLoadingModel: boolean;
    modelLoadStage: string; // For reference, to see status of model loading
    backend: string | null; // Either cpu/gpu
    backendFallbackReason: string | null;
    gpuEvent: string | null; // For debugging GPU issues
    result: ProteinEmbeddingResult | null;
    error: string | null;
}

export interface ReadsPreprocessing {
    nKmers: number | null;
    histo: [];
    used_min_count: number | null;
    elapsedMs?: number;
    /** The k the spectrum was counted at: in a multi-k run, the ladder's first. */
    k?: number;
    multik?: boolean;
}

export type AlignmentStage =
    | "loading" | "preparing" | "extracting"
    | "distances" | "obtaining-alignment"
    | "tree-distances" | "tree" | "exporting";

export interface AlignmentProgress {
    stage: AlignmentStage;
    sampleIndex: number | null;
    sampleTotal: number | null;
    sampleName: string | null;
    runId?: number;
}

export type AlignmentStageStatus = "active" | "complete" | "interrupted";

export interface AlignmentLogEntry extends AlignmentProgress {
    status: AlignmentStageStatus;
}

export interface ProcessingState {
    isPreprocessing: boolean;
    isAssembling: boolean;
    isIndexingRef: boolean;
    isMapping: boolean;
    isMappingFiles: Set<string>;  // Track which files are being mapped
    isAligning: boolean;
    isObtainingAlignment: boolean;
    alignmentLog: AlignmentLogEntry[];
    isIdentifying: boolean;
    isIdentifyingFiles: Set<string>;  // Track which files are being identified
    assemblyState: string;  // Current state from Sparrowhawk assembly
    multikLadder: number[];  // Every k of a multi-k run, once known
    multikStep: { step: number; k: number } | null;  // The multi-k step under way
    isCallingGenes: boolean;
    isCallingGenesFiles: Set<string>;
    geneCallingStep: string;
    geneCallingProgressTotal: number;
    isFilteringDeacon: boolean;
    isFilteringDeaconFiles: Set<string>;
    isDetectingAmr: boolean;
    isDetectingAmrFiles: Set<string>;
    isClustering: boolean;
    isTransmissionStandaloneClustering: boolean;
    isEmbedding: boolean;
    isEmbeddingFiles: Set<string>;
    embeddingDone: number;
    embeddingTotal: number; 
}
