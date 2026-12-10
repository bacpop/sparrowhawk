<template>
  <div class="flex flex-col gap-6 md:flex-row md:gap-0">
    <div class="w-full md:w-[350px] md:shrink-0">
      <h1 class="text-2xl font-medium mb-4 flex items-center gap-2">
        <ChartNetwork class="w-6 h-6" />
        Transmission
      </h1>

      <TransmissionHelpCollapsible />

      <TooltipProvider>
        <div class="flex flex-col gap-4">
          <div>
            <p class="flex items-center gap-1 mb-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">Maximum pairwise SNP distance for two samples to be linked. Clusters are groups of linked samples (single linkage), so two samples in one cluster can be further apart than this.</p>
                </TooltipContent>
              </Tooltip>
              SNP threshold
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSlider
                class="flex-grow"
                v-model="snp_threshold"
                :lazy="true"
                :min="1"
                :max="1000"
                :interval="1"
                :disabled="isTransmissionStandaloneClustering"
              />
              <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                {{ snp_threshold }}
              </span>
            </div>
          </div>

          <Button
            :disabled="!alignmentFile || isTransmissionStandaloneClustering"
            @click="runClustering"
            class="w-full"
            variant="outline"
            size="sm"
          >
            <Network class="mr-1 h-3 w-3" />
            Run transmission clustering
          </Button>

          <hr class="border-gray-200" />

          <div>
            <p class="text-sm mb-1">Optional metadata file (CSV)</p>
            <MetadataDropzone :file-name="metadataFileName" @select="parseMetadataCSV" @reject="onMetadataReject" />
            <div v-if="metadataError" class="mt-2 p-3 bg-red-50 border border-red-300 rounded-md text-sm text-red-800">
              {{ metadataError }}
            </div>
          </div>

          <div v-if="metadataRows.length > 0" class="flex items-center gap-2">
            <input id="transmission_enable_location" type="checkbox" v-model="enableLocationMatching" />
            <label for="transmission_enable_location" class="text-sm">Enable location matching</label>
          </div>
        </div>
      </TooltipProvider>
    </div>

    <div class="min-w-0 w-full flex-1 overflow-visible pt-0 md:overflow-hidden md:pt-12">
      <div v-if="transmissionStandaloneError" class="mx-6 mb-4 p-3 bg-red-50 border border-red-300 rounded-md text-sm text-red-800">
        {{ transmissionErrorMessage }}
      </div>

      <div v-if="transmissionStandalone.distancesCapped" role="status" class="mx-6 mb-4 p-3 bg-amber-50 border border-amber-300 rounded-md text-sm text-amber-900">
        One or more imported SNP distances exceeded the supported 32-bit range and were capped. Clustering, reported distances, and tree distances may be underestimates for those pairs.
      </div>

      <div
        v-if="!isTransmissionStandaloneClustering"
        v-bind="getRootPropsTransmission()"
        :class="[
          'p-6 mx-6 mr-0 bg-white border border-gray-200 rounded-md flex flex-col justify-center items-center gap-2 text-gray-600',
          'cursor-pointer hover:border-gray-400'
        ]"
      >
        <input v-bind="getInputPropsTransmission()" />
        <FileUp />
        <p v-if="isDragActiveTransmission">Drop alignment here ...</p>
        <p v-else>Drop or click to upload an <b>aligned FASTA/ALN</b></p>
      </div>

      <div v-else class="p-6 mx-6 bg-amber-50 border border-amber-400 rounded-md flex flex-col justify-center items-center gap-2 text-gray-600">
        <Loader2 class="w-6 h-6 text-amber-500 animate-spin" />
        <p class="text-sm text-gray-500">{{ transmissionProgressText }}</p>
      </div>

      <div v-if="alignmentFileName" class="mx-6 mr-0 mt-4 max-h-48 overflow-y-auto">
        <div class="flex items-center gap-2 py-2 px-3 bg-gray-50 rounded-md mb-2">
          <Loader2 v-if="isTransmissionStandaloneClustering" class="w-4 h-4 text-orange-500 animate-spin" />
          <Check v-else-if="hasTransmissionStandaloneClusterResults" class="w-4 h-4 text-green-500" />
          <span class="flex-grow text-sm font-mono truncate">{{ alignmentFileName }}</span>
        </div>
      </div>

      <div v-if="alignmentFile" class="mx-6 mr-0 mt-4 flex flex-wrap gap-6 items-start">
        <Button @click="clear" variant="outline" size="sm">
          <Trash2 class="mr-1 h-3 w-3" />
          Clear results
        </Button>
        <div v-if="hasTransmissionStandaloneClusterResults" class="flex flex-col gap-2">
          <span>Download clusters</span>
          <Button
            :disabled="clusterDownloadBusy || isDownloadingClusters"
            class="max-w-fit cursor-pointer"
            variant="outline"
            size="sm"
            @click="downloadClusters"
          >
            <Loader2 v-if="isDownloadingClusters" class="w-4 h-4 mr-2 animate-spin" />
            <Download v-else class="w-4 h-4 mr-2" />
            .tsv
          </Button>
        </div>
      </div>

      <p v-if="transmissionSummaryLine" class="mx-6 mr-0 mt-4 text-sm text-gray-500">
        {{ transmissionSummaryLine }}
      </p>

      <TransmissionClusterResults
        v-if="hasTransmissionStandaloneClusterResults"
        class="mx-6 mt-6"
        ref="clusterResultsPanel"
        :downloadDisabled="clusterDownloadBusy"
        @download-state="isDownloadingClusters = $event"
        :clusterResults="transmissionStandalone.clusterResults"
        :transmissionGraph="transmissionStandalone.transmissionGraph"
        :metadataRows="metadataRows"
        :enableLocationMatching="enableLocationMatching"
      />
      <section v-if="hasTransmissionStandaloneClusterResults" class="mx-6 mt-6 min-w-0">
        <h2 class="text-base font-medium mb-2">Phylogenetic tree</h2>
        <p v-if="transmissionStandalone.treeError" class="mb-2 text-sm text-red-600" role="alert">
          {{ transmissionStandalone.treeError }}
        </p>
        <TaxoniumTree v-else :tree="transmissionStandalone.tree"
          :cluster-results="transmissionStandalone.clusterResults" :metadata-rows="metadataRows"
          :enable-location-matching="enableLocationMatching" />
      </section>
    </div>
  </div>
</template>

<script lang="ts">
import { defineComponent, ref, Ref, computed, onMounted } from "vue";
import { useDropzone } from "vue3-dropzone";
import { useActions, useState } from "vuex-composition-helpers";
import { useStore } from "vuex";
import { useUploads } from "@/store/uploads";
import VueSlider from "vue-3-slider-component";
import { ChartNetwork, Check, Download, FileUp, Info, Loader2, Network, Trash2 } from "@lucide/vue";
import { Button } from "@/components/ui/button";
import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip";
import MetadataDropzone from "@/components/MetadataDropzone.vue";
import TaxoniumTree from "@/components/TaxoniumTree.vue";
import TransmissionClusterResults from "@/components/TransmissionClusterResults.vue";
import TransmissionHelpCollapsible from "@/components/help/TransmissionHelpCollapsible.vue";
import { parseTransmissionMetadataCsv } from "@/utils/transmissionMetadata";
import { formatBytes, formatDuration } from "@/utils";
import type { MetadataRow } from "@/types";

// Aligned FASTA, plain or gzipped, as the Alignment tab's own alignment.aln.gz.
const alignmentExtensions = [".fa", ".fasta", ".fas", ".fna", ".aln"].flatMap((extension) => [extension, extension + ".gz"]);

export default defineComponent({
  name: "TransmissionPage",
  props: {
    tabName: {
      type: String,
      required: true,
    },
  },
  components: {
    Button,
    ChartNetwork,
    Check,
    Download,
    FileUp,
    Info,
    Loader2,
    MetadataDropzone,
    Network,
    Trash2,
    Tooltip,
    TooltipContent,
    TooltipProvider,
    TooltipTrigger,
    TransmissionClusterResults,
    TaxoniumTree,
    TransmissionHelpCollapsible,
    VueSlider,
  },
  setup() {
    const store = useStore();
    const clusterResultsPanel = ref<InstanceType<typeof TransmissionClusterResults> | null>(null);
    const isDownloadingClusters = ref(false);

    async function downloadClusters(): Promise<void> {
      await clusterResultsPanel.value?.downloadClustersTSV();
    }

    const snp_threshold: Ref<number> = ref(20);
    const alignmentFile = useUploads("transmission");
    const alignmentFileName = computed(() => alignmentFile.value?.name ?? null);
    const metadataRows: Ref<MetadataRow[]> = ref([]);
    const metadataError: Ref<string | null> = ref(null);
    const metadataFileName: Ref<string | null> = ref(null);
    const enableLocationMatching: Ref<boolean> = ref(false);

    const { processTransmissionStandaloneCluster, resetTransmissionStandaloneResults, spawnSkaWorker } = useActions([
      "processTransmissionStandaloneCluster",
      "resetTransmissionStandaloneResults",
      "spawnSkaWorker",
    ]);

    onMounted(() => {
      if (!store.state.workerState.worker_ska_transmission) spawnSkaWorker("transmission");
    });
    const { transmissionStandalone } = useState(["transmissionStandalone"]) as any;

    function onDropTransmission(acceptFiles: File[]): void {
      const file = acceptFiles[0];
      if (!file) {
        return;
      }
      alignmentFile.value = file;
      resetTransmissionStandaloneResults();
    }

    function parseMetadataCSV(file: File): void {
      metadataError.value = null;
      metadataFileName.value = file.name;
      const reader = new FileReader();
      reader.onload = (event) => {
        try {
          metadataRows.value = parseTransmissionMetadataCsv(String(event.target?.result ?? ""));
        } catch (error) {
          metadataRows.value = [];
          metadataError.value = error instanceof Error ? error.message : String(error);
        }
      };
      reader.readAsText(file);
    }

    // A rejected drop keeps whatever metadata is already loaded.
    function onMetadataReject(message: string): void {
      metadataError.value = message;
    }

    function clear(): void {
      alignmentFile.value = null;
      snp_threshold.value = 20;
      metadataRows.value = [];
      metadataError.value = null;
      metadataFileName.value = null;
      enableLocationMatching.value = false;
      resetTransmissionStandaloneResults();
    }

    const {
      getRootProps: getRootPropsTransmission,
      getInputProps: getInputPropsTransmission,
      isDragActive: isDragActiveTransmission,
      ...restTransmission
    } = useDropzone({
      onDrop: onDropTransmission,
      accept: alignmentExtensions,
      multiple: false,
    });

    return {
      clusterResultsPanel,
      isDownloadingClusters,
      downloadClusters,
      store,
      snp_threshold,
      alignmentFile,
      alignmentFileName,
      metadataRows,
      metadataError,
      metadataFileName,
      enableLocationMatching,
      processTransmissionStandaloneCluster,
      transmissionStandalone,
      getRootPropsTransmission,
      getInputPropsTransmission,
      isDragActiveTransmission,
      parseMetadataCSV,
      onMetadataReject,
      clear,
      ...restTransmission,
    };
  },
  computed: {
    transmissionProgressText(): string {
      switch (this.transmissionStandalone.stage) {
        case "clustering": return "Computing transmission clusters…";
        case "tree": return "Building the neighbour-joining tree…";
        default: return "Reading alignment and computing distances…";
      }
    },
    clusterDownloadBusy(): boolean {
      return this.isTransmissionStandaloneClustering;
    },
    isTransmissionStandaloneClustering(): boolean {
      return this.store.getters.isTransmissionStandaloneClustering;
    },
    hasTransmissionStandaloneClusterResults(): boolean {
      return this.store.getters.hasTransmissionStandaloneClusterResults;
    },
    transmissionStandaloneError(): string | null {
      return this.store.getters.transmissionStandaloneError;
    },
    transmissionErrorMessage(): string {
      if (this.transmissionStandaloneError === 'worker_unavailable') {
        return 'Transmission clustering worker is not available. Please reload and try again.';
      }
      if (this.transmissionStandaloneError === 'memory') {
        return 'Error during processing, most likely a memory issue. Try with a smaller alignment.';
      }
      return this.transmissionStandaloneError || 'An unexpected error occurred. Please reset and try again.';
    },
    transmissionSummaryLine(): string {
      const ms = this.transmissionStandalone.elapsedMs;
      if (this.isTransmissionStandaloneClustering || ms == null) return "";
      const n = Object.keys(this.transmissionStandalone.clusterResults ?? {}).length;
      let line = `${n} sample(s) clustered · ${formatDuration(ms)}`;
      const mem = this.transmissionStandalone.wasmMemoryBytes;
      if (mem != null) line += ` · peak WebAssembly memory ${formatBytes(mem)}`;
      return line;
    },
  },
  methods: {
    runClustering(): void {
      if (!this.alignmentFile) {
        return;
      }
      this.processTransmissionStandaloneCluster({
        file: this.alignmentFile,
        snp_threshold: this.snp_threshold,
      });
    },
  },
});
</script>
