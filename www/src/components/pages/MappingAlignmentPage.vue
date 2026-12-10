<template>
  <div class="flex flex-col gap-6 md:flex-row md:gap-0">
    <div class="w-full md:w-[350px] md:shrink-0">
      <h1 class="text-2xl font-medium mb-4 flex items-center gap-2">
        <TextAlignCenter v-if="tabName === 'Mapping'" class="w-6 h-6" />
        <TreePine v-else-if="tabName === 'Alignment'" class="w-6 h-6" />
        <div v-if="tabName === 'Mapping'">
            Mapping (within species)
        </div>
        <div v-if="tabName === 'Alignment'">
            Alignment (within species)
        </div>
      </h1>

      <MappingHelpCollapsible v-if="tabName === 'Mapping'" />
      <AlignmentHelpCollapsible v-else-if="tabName === 'Alignment'" />

      <TooltipProvider>
        <div class="flex flex-col gap-4">
          <div>
            <p class="flex items-center gap-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">Controls the size of the subsequences (k-mers) used to process the reads. Maximum value is 63 for this mode. You can only set it before uploading any file.</p>
                </TooltipContent>
              </Tooltip>
              k
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSlider class="flex-grow"
                         v-model="k"
                         :lazy="true"
                         :min="5"
                         :max="63"
                         :interval="2"
                         :disabled="settingsLocked || isProcessingAny"
              />
              <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                {{ k }}
              </span>
            </div>
          </div>

          <div v-if="tabName === 'Alignment'">
            <p class="flex items-center gap-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">Controls how many samples have their split k-mers extracted at once. One additional worker computes distances and builds the alignment and tree. More workers can use more memory. The default is two (one on machines with two or fewer cores).</p>
                </TooltipContent>
              </Tooltip>
              Split-k-mer extraction workers
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSlider class="flex-grow"
                         v-model="alignmentWorkers"
                         :lazy="true"
                         :min="1"
                         :max="maxExtractionWorkers"
                         :interval="1"
                         :disabled="isAligning"
              />
              <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                {{ alignmentWorkers }}
              </span>
            </div>
          </div>

          <div>
            <p class="flex items-center gap-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">Controls the filtering of nucleotides depending on the sequencing error information.</p>
                </TooltipContent>
              </Tooltip>
              Minimum read quality
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSlider class="flex-grow"
                         v-model="min_qual"
                         :lazy="true"
                         :min="0"
                         :max="33"
                         :interval="1"
                         :disabled="isProcessingAny"
              />
              <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                {{ min_qual }}
              </span>
            </div>
          </div>
          
          <div>
            <p class="flex items-center gap-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">For reads, retain split k-mers seen at least this many times. A value of 0 or 1 disables count filtering.</p>
                </TooltipContent>
              </Tooltip>
              Min counts for k-mer filtering (reads only)
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSlider class="flex-grow"
                         v-model="min_count"
                         @change="markMinCountManual"
                         :lazy="true"
                         :min="0"
                         :max="30"
                         :interval="1"
                         :disabled="isProcessingAny"
              />
              <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                {{ min_count }}
              </span>
            </div>
          </div>

          <div>
            <p class="flex items-center gap-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">A real number between 0 and 1 that controls what proportion of reads to use for processing.</p>
                </TooltipContent>
              </Tooltip>
              Proportion of reads
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSlider class="flex-grow"
                         v-model="proportion_reads"
                         :lazy="true"
                         :min="0.05"
                         :max="1"
                         :interval="0.05"
                         :disabled="isProcessingAny"
              />
              <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                {{ proportion_reads }}
              </span>
            </div>
          </div>

          <div>
            <p class="flex items-center gap-1">
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">Either no filtering, filter only the middle base of split k-mers, or any nucleotide in a k-mer.</p>
                </TooltipContent>
              </Tooltip>
              Quality filter type
            </p>
            <div class="flex flex-row items-center w-full gap-2">
              <VueSelect class="flex-grow"
                         v-model="qual_filter"
                         :options="[
                          { label: 'No filter', value: 0},
                          { label: 'Middle base', value: 1},
                          { label: 'All bases', value: 2},
                         ]"
                         :isDisabled="isProcessingAny"
                         :isClearable=false
              />
            </div>
          </div>

          <div class="flex flex-row items-center w-full gap-2">
            <input id="rc" type="checkbox" v-model="rc" :disabled="settingsLocked || isProcessingAny"/>
            <Tooltip>
              <TooltipTrigger as-child>
                <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
              </TooltipTrigger>
              <TooltipContent>
                <p class="max-w-xs">On by default, and recommended when using reads. You can only change it before uploading any file.</p>
              </TooltipContent>
            </Tooltip>
            <label for="rc">
              Use canonical k-mers
            </label>
          </div>

          <div class="flex flex-row items-center w-full gap-2" v-if="tabName=='Mapping'">
            <input id="ambig_mask" type="checkbox" v-model="ambig_mask" :disabled="refProcessed || isProcessingAny"/>
            <Tooltip>
              <TooltipTrigger as-child>
                <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
              </TooltipTrigger>
              <TooltipContent>
                <p class="max-w-xs">Replace amiguous bases in the alignment with "N".</p>
              </TooltipContent>
            </Tooltip>
            <label for="ambig_mask">
              Mask ambiguous bases
            </label>
          </div>

          <div class="flex flex-row items-center w-full gap-2" v-if="tabName=='Mapping'">
            <input id="repeat_mask" type="checkbox" v-model="repeat_mask" :disabled="refProcessed || isProcessingAny"/>
            <Tooltip>
              <TooltipTrigger as-child>
                <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
              </TooltipTrigger>
              <TooltipContent>
                <p class="max-w-xs">Mask any repeats in the alignment with "N".</p>
              </TooltipContent>
            </Tooltip>
            <label for="repeat_mask">
              Mask repeats
            </label>
          </div>

          <!-- Transmission clustering options (Alignment tab only) -->
          <template v-if="tabName === 'Alignment'">
            <hr class="border-gray-200" />

            <div class="flex flex-row items-center w-full gap-2">
              <input id="enable_clustering" type="checkbox" v-model="enableClustering" :disabled="isProcessingAny || isClustering"/>
              <Tooltip>
                <TooltipTrigger as-child>
                  <Info class="w-3.5 h-3.5 text-gray-400 cursor-help" />
                </TooltipTrigger>
                <TooltipContent>
                  <p class="max-w-xs">Perform single-linkage transmission clustering on the alignment and display an interactive transmission graph.</p>
                </TooltipContent>
              </Tooltip>
              <label for="enable_clustering">
                Transmission clustering
              </label>
            </div>

            <div v-if="enableClustering">
              <p class="flex items-center gap-1">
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
                <VueSlider class="flex-grow"
                           v-model="snp_threshold"
                           :lazy="true"
                           :min="1"
                           :max="1000"
                           :interval="1"
                           :disabled="isClustering"
                />
                <span class="block w-[40px] text-center border border-gray-300 rounded-md text-sm">
                  {{ snp_threshold }}
                </span>
              </div>

              <Button
                v-if="hasAlignmentResults && !isClustering"
                @click="runClustering"
                class="mt-2 w-full"
                variant="outline"
                size="sm"
              >
                <Network class="mr-1 h-3 w-3" />
                Run transmission clustering
              </Button>
              <div v-else-if="isClustering" class="mt-2 flex items-center gap-2 text-sm text-gray-500">
                <Loader2 class="w-4 h-4 animate-spin text-amber-500" />
                Clustering...
              </div>

              <hr class="border-gray-200 mt-3" />

              <!-- Metadata upload -->
              <div class="mt-2">
                <p class="text-sm mb-1">Optional metadata file (CSV)</p>
                <MetadataDropzone :file-name="metadataFileName" @select="parseMetadataCSV" @reject="onMetadataReject" />
                <div v-if="metadataError"
                     class="mt-2 p-3 bg-red-50 border border-red-300 rounded-md text-sm text-red-800">
                  {{ metadataError }}
                </div>
              </div>

              <!-- Location matching -->
              <div v-if="metadataRows.length > 0" class="mt-2 flex items-center gap-2">
                <input id="enable_location" type="checkbox" v-model="enableLocationMatching" />
                <label for="enable_location" class="text-sm">Enable location matching</label>
              </div>
            </div>
          </template>

        </div>
      </TooltipProvider>
    </div>

    <div class="min-w-0 w-full flex-1 overflow-visible pt-0 md:overflow-hidden md:pt-12">

      <div v-if="skaError"
           class="mx-6 mb-4 p-3 bg-red-50 border border-red-300 rounded-md text-sm text-red-800">
        <template v-if="skaError === 'memory'">
          Error during processing — most likely a memory issue. Try with fewer or smaller files.
        </template>
        <template v-else>
          {{ tabName === 'Mapping' ? 'Mapping failed' : 'Alignment failed' }}: {{ skaError }}
        </template>
      </div>

      <!-- Mapping tab -->
      <div v-if="tabName=='Mapping'">

        <!-- Single dropzone - always visible -->
        <div v-bind='getRootPropsMapping()'
             :class="[
               'p-6 mx-6 mr-0 bg-white border border-gray-200 rounded-md flex flex-col justify-center items-center gap-2 text-gray-600',
               isProcessingAny ? 'opacity-50 cursor-not-allowed' : 'cursor-pointer hover:border-gray-400'
             ]">
          <input v-bind='getInputPropsMapping()' :disabled="isProcessingAny"/>
          <FileUp/>
          <p v-if='isDragActiveMapping'>
            Drop files here ...
          </p>
          <p v-else>
            Drop or click to upload your <b>{{ dropzonePrompt }}</b>
          </p>
        </div>

        <p v-if="isIndexingRef" class="mx-6 mr-0 mt-4 text-sm text-gray-500">
          Indexing reference...
        </p>
        <p v-else-if="isMapping" class="mx-6 mr-0 mt-4 text-sm text-gray-500">
          Mapping...
        </p>
        <p v-else-if="mappingSummaryLine" class="mx-6 mr-0 mt-4 text-sm text-gray-500">
          {{ mappingSummaryLine }}
        </p>

        <!-- File list with status and download button -->
        <div class="flex flex-row gap-2 w-full mt-4">
          <div v-if="uploadedFiles.length > 0" class="mx-6 w-1/2 flex-grow">
            <div v-for="file in uploadedFiles" :key="file.name"
                 class="flex items-center gap-2 py-2 px-3 bg-gray-50 rounded-md mb-2">

              <Loader2 v-if="getFileStatus(file) === 'indexing'" class="w-4 h-4 text-blue-500 animate-spin"/>
              <Loader2 v-else-if="getFileStatus(file) === 'mapping'" class="w-4 h-4 text-orange-500 animate-spin"/>
              <Check v-else-if="getFileStatus(file) === 'done'" class="w-4 h-4 text-green-500"/>

              <span class="flex-grow text-sm font-mono truncate">
                {{ file.name }}
              </span>
              <span v-if="file.type === 'reference'" class="text-xs text-gray-400">(ref)</span>
            </div>
          </div>
          <div v-if="hasMappingResults" class="w-1/2 flex-grow">
            <DownloadButtonSka />
          </div>
        </div>
        

        <!-- Reset button -->
        <Button v-if="uploadedFiles.length > 0" :disabled="isProcessingAny" @click="resetAll" class="mx-6 mr-0 mt-4" variant="outline" size="sm">
          <Trash2 class="mr-1 h-3 w-3" />
          Clear results
        </Button>

        <div v-if="hasMappingResults" class="mx-6 mt-6">
          <div class="w-full">
            <MSAViewer
              :data="mappingMSAData"
              filename="Mapping Results"
              :show-header="false"
              class="h-[400px] w-full"
            />
          </div>
        </div>

        <slot name="mapping"/>
      </div>

      <!-- Alignment tab -->
      <div v-else-if="tabName=='Alignment'">
        <p v-if="alignmentClosed" class="mx-6 mb-4 text-sm text-gray-600">
          {{ alignmentInvalidated ? 'Processing failed. Clear results to start another dataset.' :
            'This dataset is closed to new samples. Clear results to start another.' }}
        </p>
        <div v-if="!isProcessingAny && !alignmentClosed"
             v-bind='getRootPropsQueryAlign()'
             :class="[
               'p-6 mx-6 mr-0 bg-white border border-gray-200 rounded-md flex flex-col justify-center items-center gap-2 text-gray-600',
               'cursor-pointer hover:border-gray-400'
             ]">
          <input v-bind='getInputPropsQueryAlign()'/>
          <FileUp/>
          <p v-if='isDragActiveQueryAlign'>
            Drop files here ...
          </p>
          <p v-else>
            Drop or click to upload <b>files to be aligned</b>
          </p>
        </div>

        <div v-if="isAligning || isObtainingAlignment || alignmentLog.length > 0"
             class="p-6 mx-6 bg-amber-50 border border-amber-400 rounded-md text-gray-600">
          <div v-if="isAligning && alignmentLog.length === 0"
               class="flex items-center gap-2 text-sm" role="status" aria-live="polite">
            <Loader2 class="w-5 h-5 text-amber-500 animate-spin"/>
            <span class="font-semibold text-gray-800">Loading alignment engine…</span>
          </div>
          <ol v-if="alignmentLog.length > 0"
              class="flex flex-col gap-2"
              role="log"
              aria-live="polite"
              aria-relevant="additions text"
              aria-atomic="false">
            <li v-for="progress in alignmentLog"
                :key="progress.stage"
                class="flex flex-col gap-1 text-sm">
              <div class="flex items-center gap-2">
                <Loader2 v-if="(isAligning || isObtainingAlignment) && progress.status === 'active'"
                         class="w-4 h-4 shrink-0 text-amber-500 animate-spin" aria-hidden="true"/>
                <Check v-else-if="progress.status === 'complete'"
                       class="w-4 h-4 shrink-0 text-green-600" aria-hidden="true"/>
                <CircleAlert v-else-if="progress.status === 'interrupted'"
                             class="w-4 h-4 shrink-0 text-red-600" aria-hidden="true"/>
                <span class="sr-only">{{ progress.status === 'active' ? 'In progress:' :
                  progress.status === 'complete' ? 'Completed:' : 'Interrupted:' }}</span>
                <span class="font-semibold text-gray-800">
                  {{ alignmentStageLabel(progress) }}
                </span>
              </div>
              <span v-if="progress.sampleName" class="ml-6 text-xs text-gray-600 font-mono truncate">
                {{ progress.sampleName }}
              </span>
            </li>
          </ol>
        </div>

        <!-- File list with status -->
        <div v-if="uploadedAlignmentFiles.length > 0" class="mx-6 mr-0 mt-4 max-h-48 overflow-y-auto">
          <div v-for="fileName in uploadedAlignmentFiles" :key="fileName"
               class="flex items-center gap-2 py-2 px-3 bg-gray-50 rounded-md mb-2">
            <Loader2 v-if="isAligning" class="w-4 h-4 text-orange-500 animate-spin"/>
            <Check v-else-if="hasAlignmentResults" class="w-4 h-4 text-green-500"/>
            <span class="flex-grow text-sm font-mono truncate">
              {{ fileName }}
            </span>
          </div>
        </div>


        <p v-if="alignmentSummaryLine" class="mx-6 mr-0 mt-4 text-sm text-gray-500">
          {{ alignmentSummaryLine }}
        </p>

        <div v-if="hasAlignmentResults || hasClusterResults" class="px-8 flex flex-wrap gap-6 items-start">
          <DownloadButtonSkaAlignment v-if="hasAlignmentResults" />
          <div v-if="hasClusterResults" class="flex flex-col gap-2">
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

        <!-- Reset button -->
        <Button v-if="uploadedAlignmentFiles.length > 0 && !isProcessingAny" :disabled="isProcessingAny" @click="resetAll" class="mx-6 mt-4" variant="outline" size="sm">
          <Trash2 class="mr-1 h-3 w-3" />
          Clear results
        </Button>

        <TransmissionClusterResults
          v-if="hasClusterResults"
          class="mx-6 mt-6"
          ref="clusterResultsPanel"
          :downloadDisabled="clusterDownloadBusy"
          @download-state="isDownloadingClusters = $event"
          :clusterResults="allResults_ska.clusterResults"
          :transmissionGraph="allResults_ska.transmissionGraph"
          :metadataRows="metadataRows"
          :enableLocationMatching="enableLocationMatching"
        />

        <slot name="alignment" :metadata-rows="metadataRows" :enable-location-matching="enableLocationMatching"/>
      </div>
    </div>
  </div>
</template>

<script lang="ts">
import { defineComponent, ref, Ref, computed, onMounted } from "vue";
import { useDropzone } from "vue3-dropzone";
import { useActions, useState } from "vuex-composition-helpers";
import { useStore } from "vuex";
import { useUploads } from "@/store/uploads";
import VueSlider from 'vue-3-slider-component';
import VueSelect from "vue3-select-component";
import "vue3-select-component/styles";
import { Check, Download, CircleAlert, FileUp, Loader2, Info, Network, TextAlignCenter, TreePine, Trash2 } from "@lucide/vue";
import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip";
import { Button } from "@/components/ui/button";
import MappingHelpCollapsible from "@/components/help/MappingHelpCollapsible.vue";
import AlignmentHelpCollapsible from "@/components/help/AlignmentHelpCollapsible.vue";
import DownloadButtonSka from "@/components/SequenceViewer/DownloadButtonSka.vue";
import DownloadButtonSkaAlignment from "@/components/SequenceViewer/DownloadButtonSkaAlignment.vue";
import { MSAViewer } from "@/components/MSAViewer";
import MetadataDropzone from "@/components/MetadataDropzone.vue";
import TransmissionClusterResults from "@/components/TransmissionClusterResults.vue";
import {
  fastaExtensionsWithDotAndCompressList,
  fastqExtensionsWithDotAndCompressList,
  fastxExtensionsWithDotAndCompressList,
  formatBytes,
  formatDuration,
  getMaxAlignmentExtractionWorkers,
} from "@/utils";
import { parseTransmissionMetadataCsv } from "@/utils/transmissionMetadata";
import type { AlignmentLogEntry, AlignmentProgress, AlignmentStage, MappingUpload, SkaRole } from "@/types";

export default defineComponent({
  name: "MappingAlignmentPage",
  props: {
    tabName: {
      type: String,
      required: true
    }
  },
  components: {
    VueSlider,
    VueSelect,
    FileUp,
    Loader2,
    Check,
    Download,
    CircleAlert,
    Info,
    Network,
    TextAlignCenter,
    TreePine,
    Trash2,
    Tooltip,
    TooltipContent,
    TooltipProvider,
    TooltipTrigger,
    Button,
    MappingHelpCollapsible,
    AlignmentHelpCollapsible,
    DownloadButtonSka,
    DownloadButtonSkaAlignment,
    MSAViewer,
    MetadataDropzone,
    TransmissionClusterResults,
  },
  setup(props) {
    const store = useStore();
    // Mapping and Alignment share this page, but each has its own ska worker.
    const skaRole: SkaRole = props.tabName === "Mapping" ? "mapping" : "alignment";
    const clusterResultsPanel = ref<InstanceType<typeof TransmissionClusterResults> | null>(null);
    const isDownloadingClusters = ref(false);

    async function downloadClusters(): Promise<void> {
      await clusterResultsPanel.value?.downloadClustersTSV();
    }

    // On Alignment, k and reverse complement start from the existing dataset: its controls are
    // locked, and after a tab switch the defaults would reject every new sample.
    const dataset = skaRole === "alignment" ? store.state.allResults_ska.alignResults[0] : undefined;
    const k: Ref<number> = ref(dataset?.aligned ? dataset.k : 31);
    const min_qual: Ref<number> = ref(20);
    const min_count: Ref<number> = ref(5);
    const minCountManuallySet: Ref<boolean> = ref(false);
    const proportion_reads: Ref<number> = ref(1);
    const maxExtractionWorkers = getMaxAlignmentExtractionWorkers();
    const alignmentWorkers: Ref<number> = ref(Math.min(2, maxExtractionWorkers));
    const qual_filter: Ref<number> = ref(2);
    const rc: Ref<boolean> = ref(dataset?.aligned ? dataset.rc : true);
    const ambig_mask: Ref<boolean> = ref(false);
    const repeat_mask: Ref<boolean> = ref(false);
    const enableClustering: Ref<boolean> = ref(false);
    const snp_threshold: Ref<number> = ref(20);
    const uploadedFiles = useUploads("mapping");
    const uploadedAlignmentFiles = useUploads("alignment");
    const metadataRows: Ref<{ id: string; date: string; location: string }[]> = ref([]);
    const metadataError: Ref<string | null> = ref(null);
    const metadataFileName: Ref<string | null> = ref(null);
    const enableLocationMatching: Ref<boolean> = ref(false);


    const {
      processRef,
      processQueryMap,
      processQueryAlign,
      processCluster,
      resetMappingResults,
      resetAlignmentResults,
      spawnSkaWorker
    } = useActions(["processRef", "processQueryMap", "processQueryAlign", "processCluster", "resetMappingResults", "resetAlignmentResults", "spawnSkaWorker"]);

    onMounted(() => {
      if (!store.state.workerState[`worker_ska_${skaRole}`]) spawnSkaWorker(skaRole);
    });
    const { allResults_ska } = useState(["allResults_ska"]) as any;

    const refProcessed = computed(() => store.getters.refProcessed);
    const isIndexingRef = computed(() => store.getters.isIndexingRef);
    const isMapping = computed(() => store.getters.isMapping);

    function markMinCountManual(): void {
      minCountManuallySet.value = true;
    }

    function setMinCountDefaultForFiles(files: File[]): void {
      if (minCountManuallySet.value || files.length === 0) return;

      const hasReadFiles = files.some(file =>
        fastqExtensionsWithDotAndCompressList.some(extension => file.name.toLowerCase().endsWith(extension))
      );
      const allFastaFiles = files.every(file =>
        fastaExtensionsWithDotAndCompressList.some(extension => file.name.toLowerCase().endsWith(extension))
      );

      if (hasReadFiles) {
        min_count.value = 5;
      } else if (allFastaFiles) {
        min_count.value = 0;
      }
    }

    function onDropMapping(acceptFiles: File[]): void {
      if (!refProcessed.value && !isIndexingRef.value) {
        // First upload is reference
        uploadedFiles.value = [{ name: acceptFiles[0].name, type: 'reference' }];
        processRef({
          acceptFiles: acceptFiles,
          k: k.value, 
          rc: rc.value,
          ambig_mask: ambig_mask.value,
          repeat_mask: repeat_mask.value,
        });
      } else if (refProcessed.value && !isMapping.value) {
        // Subsequent uploads are query files
        setMinCountDefaultForFiles(acceptFiles);
        const newFiles = acceptFiles.map(f => ({ name: f.name, type: 'query' as const }));
        uploadedFiles.value = [...uploadedFiles.value, ...newFiles];
        processQueryMap({ 
          acceptFiles: acceptFiles, 
          proportion_reads: proportion_reads.value,
          min_count: min_count.value,
          min_qual: min_qual.value,
          qual_filter: qual_filter.value, });
      }
    }

    async function onDropQueryAlign(acceptFiles: File[]): Promise<void> {
      const p = store.state.processingState;
      const dataset = store.state.allResults_ska.alignResults[0];
      if (p.isAligning || p.isObtainingAlignment || p.isClustering ||
          dataset?.alignmentFrozen || dataset?.invalidated) return;
      const previousFiles = [...uploadedAlignmentFiles.value];
      setMinCountDefaultForFiles(acceptFiles);
      const newNames = acceptFiles.map(f => f.name);
      // Append new files to the existing list, avoiding duplicates
      const existingNames = new Set(uploadedAlignmentFiles.value);
      uploadedAlignmentFiles.value = [...uploadedAlignmentFiles.value, ...newNames.filter((name) => !existingNames.has(name))];
      const outcome = await processQueryAlign({
        acceptFiles: acceptFiles,
        k: k.value,
        proportion_reads: proportion_reads.value, 
        rc: rc.value,
        min_count: min_count.value,
        min_qual: min_qual.value,
        qual_filter: qual_filter.value,
        extraction_workers: alignmentWorkers.value,
     });
      if (!outcome?.success && !outcome?.invalidated) uploadedAlignmentFiles.value = previousFiles;
    }

    function parseMetadataCSV(file: File): void {
      metadataError.value = null;
      metadataFileName.value = file.name;
      const reader = new FileReader();
      reader.onload = (e) => {
        try {
          metadataRows.value = parseTransmissionMetadataCsv(String(e.target?.result ?? ""));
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

    // Clears this tab only: the other one keeps its worker and results.
    function resetAll(): void {
      if (skaRole === "mapping") {
        if (store.getters.isIndexingRef || store.getters.isMapping) return;
        uploadedFiles.value = [];
        resetMappingResults();
        return;
      }
      const p = store.state.processingState;
      if (p.isAligning || p.isObtainingAlignment || p.isClustering) return;
      uploadedAlignmentFiles.value = [];
      enableClustering.value = false;
      snp_threshold.value = 20;
      metadataRows.value = [];
      metadataError.value = null;
      metadataFileName.value = null;
      enableLocationMatching.value = false;
      resetAlignmentResults();
    }

    const {
      getRootProps: getRootPropsMapping,
      getInputProps: getInputPropsMapping,
      isDragActive: isDragActiveMapping,
      ...restMapping
    } = useDropzone({
      onDrop: onDropMapping,
      accept: fastxExtensionsWithDotAndCompressList
    });

    const {
      getRootProps: getRootPropsQueryAlign,
      getInputProps: getInputPropsQueryAlign,
      isDragActive: isDragActiveQueryAlign,
      ...restQueryAlign
    } = useDropzone({
      onDrop: onDropQueryAlign,
      accept: fastxExtensionsWithDotAndCompressList
    });

    return {
      clusterResultsPanel,
      isDownloadingClusters,
      downloadClusters,
      store,
      k,
      min_qual,
      min_count,
      markMinCountManual,
      proportion_reads,
      maxExtractionWorkers,
      alignmentWorkers,
      qual_filter,
      rc,
      ambig_mask,
      repeat_mask,
      enableClustering,
      snp_threshold,
      resetAll,
      uploadedFiles,
      uploadedAlignmentFiles,
      processCluster,
      getRootPropsMapping,
      getInputPropsMapping,
      isDragActiveMapping,
      getRootPropsQueryAlign,
      getInputPropsQueryAlign,
      isDragActiveQueryAlign,
      allResults_ska,
      metadataRows,
      metadataError,
      metadataFileName,
      enableLocationMatching,
      parseMetadataCSV,
      onMetadataReject,
      ...restMapping,
      ...restQueryAlign
    };
  },
  computed: {
    clusterDownloadBusy(): boolean {
      return this.isProcessingAny || this.isClustering;
    },
    skaError(): string | null {
      return this.tabName === "Mapping" ? this.store.getters.skaMappingError : this.store.getters.skaError;
    },
    refProcessed(): boolean {
      return this.store.getters.refProcessed;
    },
    refName(): string {
      return this.store.getters.refName;
    },
    isIndexingRef(): boolean {
      return this.store.getters.isIndexingRef;
    },
    isMapping(): boolean {
      return this.store.getters.isMapping;
    },
    isAligning(): boolean {
      return this.store.getters.isAligning;
    },
    isObtainingAlignment(): boolean { return this.store.getters.isObtainingAlignment; },
    alignmentClosed(): boolean {
      const result = this.allResults_ska.alignResults[0];
      return result?.alignmentFrozen === true || result?.invalidated === true;
    },
    alignmentInvalidated(): boolean { return this.allResults_ska.alignResults[0]?.invalidated === true; },
    alignmentLog(): AlignmentLogEntry[] {
      return this.store.getters.alignmentLog;
    },
    isProcessingAny(): boolean {
      // This tab's own work: Mapping, Alignment and Transmission no longer share a worker.
      const g = this.store.getters;
      return this.tabName === "Mapping"
        ? g.isIndexingRef || g.isMapping
        : g.isAligning || g.isObtainingAlignment || g.isClustering;
    },
    /** k and reverse complement are fixed by the reference (Mapping) or the dataset (Alignment). */
    settingsLocked(): boolean {
      return this.tabName === "Mapping" ? this.refProcessed : this.hasAlignmentResults;
    },
    isClustering(): boolean {
      return this.store.getters.isClustering;
    },
    hasClusterResults(): boolean {
      return this.store.getters.hasClusterResults;
    },
    hasAlignmentResults(): boolean {
      return this.allResults_ska.alignResults[0] && this.allResults_ska.alignResults[0].aligned;
    },
    hasMappingResults(): boolean {
      return Object.values(this.allResults_ska.mapResults).some((mapping: any) =>
        (mapping?.mapped_sequences?.length ?? 0) > 0
      );
    },
    mappingSummaryLine(): string {
      if (!this.hasMappingResults) return "";
      const done = Object.values(this.allResults_ska.mapResults).filter((mapping: any) =>
        (mapping?.mapped_sequences?.length ?? 0) > 0
      );
      const total = done.reduce((sum: number, mapping: any) => sum + (mapping.elapsedMs ?? 0), 0);
      if (total === 0) return "";
      let line = `${done.length} sample(s) mapped · ${formatDuration(total)}`;
      const mem = Math.max(0, ...done.map((mapping: any) => mapping.wasmMemoryBytes ?? 0));
      if (mem > 0) line += ` · peak WebAssembly memory ${formatBytes(mem)}`;
      return line;
    },
    alignmentSummaryLine(): string {
      const alignment = this.allResults_ska.alignResults[0];
      if (!this.hasAlignmentResults || alignment?.elapsedMs == null) return "";
      let line = `${alignment.names?.length ?? 0} sample(s) aligned · ${formatDuration(alignment.elapsedMs)}`;
      if (alignment.wasmMemoryBytes != null) line += ` · peak WebAssembly memory (aggregator worker) ${formatBytes(alignment.wasmMemoryBytes)}`;
      return line;
    },
    // Convert mapping results to MSA format for the viewer
    mappingMSAData(): { id: string; sequence: string }[] {
      const results: { id: string; sequence: string }[] = [];

      // Add reference sequence first
      if (this.allResults_ska.ref && this.allResults_ska.ref.length > 0) {
        const refSeq = this.allResults_ska.ref.join('');
        console.log('[mappingMSAData] ref sequence length:', refSeq.length);
        results.push({
          id: this.refName || 'Reference',
          sequence: refSeq
        });
      }

      // Add mapped sequences
      for (const fileName of Object.keys(this.allResults_ska.mapResults)) {
        const mapping = this.allResults_ska.mapResults[fileName];
        if (mapping?.mapped_sequences && mapping.mapped_sequences.length > 0) {
          const seq = mapping.mapped_sequences.join('');
          console.log('[mappingMSAData] mapped sequence length:', seq.length, 'for', fileName);
          results.push({
            id: fileName,
            sequence: seq
          });
        }
      }

      console.log('[mappingMSAData] total sequences:', results.length);
      return results;
    },
    dropzonePrompt(): string {
      if (!this.refProcessed && !this.isIndexingRef) {
        return 'reference fasta file';
      }
      return 'files to be mapped';
    }
  },

  methods: {
    clear(): void {
      this.resetAll();
    },
    runClustering(): void {
      this.processCluster({ snp_threshold: this.snp_threshold });
    },
    alignmentStageLabel(progress: AlignmentProgress): string {
      const labels: Record<AlignmentStage, string> = {
        loading: "Loading alignment engine",
        preparing: "Preparing samples",
        extracting: "Extracting split k-mers",
        distances: "Computing distances and adding samples",
        "obtaining-alignment": "Obtaining alignment...",
        "tree-distances": "Preparing tree distances",
        tree: "Building tree",
        exporting: "Preparing results",
      };
      const label = labels[progress.stage];
      if (progress.sampleIndex !== null && progress.sampleTotal !== null) {
        return `${label} (${progress.sampleIndex}/${progress.sampleTotal})`;
      }
      return label;
    },
    getFileStatus(file: MappingUpload): 'indexing' | 'mapping' | 'done' {
      if (file.type === 'reference') {
        if (this.isIndexingRef) return 'indexing';
        if (this.refProcessed) return 'done';
      } else {
        // Query file - check if mapped_sequences has data
        const result = this.allResults_ska.mapResults[file.name];
        if (this.isMapping) return 'mapping';
        if (result?.mapped_sequences?.length > 0 || !this.isMapping) return 'done';
      }
      return 'mapping';
    }
  },
});
</script>

<style scoped>
</style>
