<template>
  <Collapsible v-model:open="isOpen" class="border border-gray-200 rounded-lg bg-white mb-4">
    <CollapsibleTrigger class="flex items-center justify-between w-full p-3 hover:bg-gray-50 rounded-lg">
      <div class="flex items-center gap-2">
        <HelpCircle class="w-4 h-4 text-gray-500" />
        <span class="font-medium text-sm">How to use Taxonomic ID</span>
      </div>
      <ChevronDown
        class="w-4 h-4 text-gray-500 transition-transform duration-200"
        :class="{ 'rotate-180': isOpen }"
      />
    </CollapsibleTrigger>

    <CollapsibleContent class="px-3 pb-3">
      <Tabs default-value="overview" class="mt-2">
        <TabsList class="grid w-full grid-cols-2 h-8">
          <TabsTrigger value="overview" class="text-xs">Overview</TabsTrigger>
          <TabsTrigger value="parameters" class="text-xs">Parameters</TabsTrigger>
        </TabsList>

        <div class="mt-3 text-sm text-gray-600 max-h-64 overflow-y-auto">
          <TabsContent value="overview" class="space-y-4">
            <p>
              Here you can identify the species of bacterial genomic sequences: reads in FASTQ format (an R1/R2 pair of
              files is analysed as one sample) or assemblies in FASTA format, gzipped or not. Just
              "upload" (load into memory) your files, and for each sample you will obtain the references from the three
              best-matching ranks of the index, each with its estimated average nucleotide identity (ANI); references tied at a
              rank are all shown. You can check the documentation for more information on how this works.
            </p>

            <div>
              <p class="font-medium text-gray-900 mb-2">Example record and files</p>
              <p class="text-sm">
                <a href="https://www.ebi.ac.uk/ena/browser/view/GCA_004138665.1" target="_blank" class="text-blue-600 hover:underline"><i>Klebsiella pneumoniae</i> assembly: GCA_004138665.1</a>
              </p>
              <ul class="list-disc list-inside mt-1">
                <li>
                  <a href="https://www.ebi.ac.uk/ena/browser/api/fasta/GCA_004138665.1?download=true&gzip=true" class="text-blue-600 hover:underline">GCA_004138665.1.fasta.gz</a>
                </li>
              </ul>
            </div>
          </TabsContent>

          <TabsContent value="parameters">
            <dl class="space-y-3">
              <div>
                <dt class="font-medium text-gray-900">Minimum read quality</dt>
                <dd class="ml-4">Bases of FASTQ reads with a Phred quality score below this value are discarded (treated like an N). An integer from 0 to 33; by default, 20. Ignored for FASTA input.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Minimum counts for k-mer filtering</dt>
                <dd class="ml-4">Minimum number of times a k-mer must appear in the reads to be used, which removes most sequencing errors. An integer from 1 to 30 (1 disables the filter); by default, 5. Ignored for FASTA input.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Proportion of reads</dt>
                <dd class="ml-4">When using reads (FASTQ), this subsamples them evenly through each file to make the analysis faster. A real number from 0.05 to 1; by default 1. Ignored for FASTA input.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Workers</dt>
                <dd class="ml-4">When uploading multiple files, they are processed in parallel workers, one sample per worker. More workers speed up processing of multiple files, but also use more memory: each worker identifying reads holds a k-mer counting filter of about 200 MB.</dd>
              </div>
            </dl>
          </TabsContent>
        </div>
      </Tabs>
    </CollapsibleContent>
  </Collapsible>
</template>

<script lang="ts">
import { defineComponent, ref } from "vue";
import { HelpCircle, ChevronDown } from "@lucide/vue";
import {
  Collapsible,
  CollapsibleContent,
  CollapsibleTrigger,
} from "@/components/ui/collapsible";
import {
  Tabs,
  TabsContent,
  TabsList,
  TabsTrigger,
} from "@/components/ui/tabs";

export default defineComponent({
  name: "TaxonomicIDHelpCollapsible",
  components: {
    HelpCircle,
    ChevronDown,
    Collapsible,
    CollapsibleContent,
    CollapsibleTrigger,
    Tabs,
    TabsContent,
    TabsList,
    TabsTrigger,
  },
  setup() {
    const isOpen = ref(false);
    return { isOpen };
  },
});
</script>
