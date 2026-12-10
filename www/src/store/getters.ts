import {RootState} from "@/store/state";
import {GetterTree} from "vuex";

export const getters: GetterTree<RootState, RootState> = {
    wasmRuntimeStatus(state: RootState) {
        return state.wasmRuntimeStatus;
    },
    // Processing state getters
    isPreprocessing(state: RootState): boolean {
        return state.processingState.isPreprocessing;
    },
    isAssembling(state: RootState): boolean {
        return state.processingState.isAssembling;
    },
    isIndexingRef(state: RootState): boolean {
        return state.processingState.isIndexingRef;
    },
    isMapping(state: RootState): boolean {
        return state.processingState.isMapping;
    },
    isMappingFiles(state: RootState): Set<string> {
        return state.processingState.isMappingFiles;
    },
    isAligning(state: RootState): boolean {
        return state.processingState.isAligning;
    },
    isObtainingAlignment(state: RootState): boolean {
        return state.processingState.isObtainingAlignment;
    },
    alignmentLog(state: RootState) {
        return state.processingState.alignmentLog;
    },
    isIdentifying(state: RootState): boolean {
        return state.processingState.isIdentifying;
    },
    isAnyProcessing(state: RootState): boolean {
        return state.processingState.isPreprocessing ||
            state.processingState.isAssembling ||
            state.processingState.isIndexingRef ||
            state.processingState.isMapping ||
            state.processingState.isAligning ||
            state.processingState.isObtainingAlignment ||
            state.processingState.isIdentifying ||
            state.processingState.isDetectingAmr ||
            state.processingState.isEmbedding;
    },
    assemblyState(state: RootState): string {
        return state.processingState.assemblyState;
    },
    /** Where a multi-k run is along its ladder, for the page's progress box; empty for a single k. */
    multikProgress(state: RootState): string {
        const { multikStep, multikLadder } = state.processingState;
        if (!multikStep) return "";
        return multikLadder.length > 0
            ? `Multi-k: step ${multikStep.step} of ${multikLadder.length} (k = ${multikStep.k})`
            : `Multi-k: step ${multikStep.step} (k = ${multikStep.k}; the ladder is set after this k)`;
    },
    readsProcessing(state: RootState) {
        return (state.readsFileNames != null && state.allResults.nContigs == null);
    },
    readsPreprocessing(state: RootState) {
        return (state.readsFileNames != null && state.allResults.nContigs == null && state.readsPreprocessing.nKmers == null);
    },
    readsPreprocessed(state: RootState) {
        return (state.readsPreprocessing.nKmers != null);
    },
    queryAssembled(state: RootState) {
        return state.allResults.fastaGz !== null;
    },
    getErrors(state: RootState) {
        return (state.errors != "");
    },
    getErrorType(state: RootState) {
        return state.errors;
    },
    getErrorMessage(state: RootState) {
        return state.errorMessage;
    },
    readsName(state: RootState) {
        return state.readsFileNames;
    },

    // SKA
    refProcessed(state: RootState) {
        console.log("Ref processed (getters)")
        return state.refSet != null;
    },
    refName(state: RootState) {
        return state.refSet == null ? "" : state.refSet;
    },
    queryProcessed(state: RootState) {
        const first_input: string = Object.keys(state.allResults_ska.mapResults)[0]
        console.log(state.allResults_ska.mapResults[first_input] ? state.allResults_ska.mapResults[first_input].mapped : false)
        return state.allResults_ska.mapResults[first_input] ? state.allResults_ska.mapResults[first_input].mapped : false;
    },
    alignmentProcessed(state: RootState) {
        return state.allResults_ska.alignResults[0] ? state.allResults_ska.alignResults[0].aligned : false;
    },

    // SKETCHLIB
    sampleIdentified(state: RootState) {
        return Object.keys(state.allResults_sketchlib.results).length > 0;
    },
    isIdentifyingFiles(state: RootState): Set<string> {
        return state.processingState.isIdentifyingFiles;
    },
    sketchlibResults(state: RootState) {
        return state.allResults_sketchlib.results;
    },
    
    // ORPHOS
    genesCalled(state: RootState) {
        return Object.keys(state.allResults_orphos.results).length > 0;
    },
    callingGenes(state: RootState) {
        return state.processingState.isCallingGenes;
    },
    orphosResults(state: RootState) {
        return state.allResults_orphos.results;
    },
    callingGenesFiles(state: RootState): Set<string> {
        return state.processingState.isCallingGenesFiles;
    },
    geneCallingStep(state: RootState): string {
        return state.processingState.geneCallingStep;
    },
    geneCallingProgressTotal(state: RootState): number {
        return state.processingState.geneCallingProgressTotal;
    },

    // SKA clustering
    hasClusterResults(state: RootState): boolean { return state.allResults_ska.clusterResults !== null; },
    isClustering(state: RootState): boolean      { return state.processingState.isClustering; },
    hasTransmissionStandaloneClusterResults(state: RootState): boolean { return state.transmissionStandalone.clusterResults !== null; },
    isTransmissionStandaloneClustering(state: RootState): boolean { return state.processingState.isTransmissionStandaloneClustering; },
    transmissionStandaloneError(state: RootState) { return state.transmissionStandalone.error; },

    // SKA errors
    skaError(state: RootState)       { return state.allResults_ska.error; },
    skaMappingError(state: RootState) { return state.allResults_ska.mappingError; },
    // SKETCHLIB errors
    sketchlibError(state: RootState) { return state.allResults_sketchlib.error; },
    // ORPHOS errors
    orphosError(state: RootState)    { return state.allResults_orphos.error; },
    // DEACON errors
    deaconError(state: RootState)    { return state.allResults_deacon.error; },
    // AMR errors
    amrError(state: RootState)       { return state.allResults_amr.error; },

    // DEACON
    deaconIndexLoaded(state: RootState)    { return state.allResults_deacon.indexLoaded; },
    isLoadingDeaconIndex(state: RootState) { return state.allResults_deacon.isLoadingIndex; },
    isFilteringDeacon(state: RootState)    { return state.processingState.isFilteringDeacon; },
    filteringDeaconFiles(state: RootState): Set<string> { return state.processingState.isFilteringDeaconFiles; },
    deaconFiltered(state: RootState)       { return Object.keys(state.allResults_deacon.results).length > 0; },
    deaconResults(state: RootState)        { return state.allResults_deacon.results; },

    // AMR
    amrIndexLoaded(state: RootState)    { return state.allResults_amr.indexLoaded; },
    isLoadingAmrIndex(state: RootState) { return state.allResults_amr.isLoadingIndex; },
    isDetectingAmr(state: RootState)    { return state.processingState.isDetectingAmr; },
    detectingAmrFiles(state: RootState): Set<string> { return state.processingState.isDetectingAmrFiles; },
    amrDetected(state: RootState)       { return state.allResults_amr.result !== null; },
    amrResult(state: RootState)         { return state.allResults_amr.result; },

    // ESM / PROTEIN EMBEDDINGS
    esmError(state: RootState)          { return state.allResults_esm.error; },
    esmModelLoaded(state: RootState)    { return state.allResults_esm.modelLoaded; },
    isLoadingEsmModel(state: RootState) { return state.allResults_esm.isLoadingModel; },
    esmModelLoadStage(state: RootState) { return state.allResults_esm.modelLoadStage; },
    esmBackend(state: RootState)        { return state.allResults_esm.backend; },
    esmBackendFallbackReason(state: RootState) { return state.allResults_esm.backendFallbackReason; },
    esmGpuEvent(state: RootState)       { return state.allResults_esm.gpuEvent; },
    isEmbedding(state: RootState)       { return state.processingState.isEmbedding; },
    embeddingFiles(state: RootState): Set<string> { return state.processingState.isEmbeddingFiles; },
    embeddingProgress(state: RootState) {
        return {
            done: state.processingState.embeddingDone,
            total: state.processingState.embeddingTotal,
        };
    },
    embeddingsComputed(state: RootState) { return state.allResults_esm.result !== null; },
    esmResult(state: RootState)          { return state.allResults_esm.result; },

    gpuAdapters(state: RootState)        { return state.gpuAdapters; },
}
