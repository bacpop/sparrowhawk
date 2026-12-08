<template>
  <Collapsible v-model:open="isOpen" class="border border-gray-200 rounded-lg bg-white mb-4">
    <CollapsibleTrigger class="flex items-center justify-between w-full p-3 hover:bg-gray-50 rounded-lg">
      <div class="flex items-center gap-2">
        <HelpCircle class="w-4 h-4 text-gray-500" />
        <span class="font-medium text-sm">How to use Transmission</span>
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
          <TabsTrigger value="inputs" class="text-xs">Inputs</TabsTrigger>
        </TabsList>

        <div class="mt-3 text-sm text-gray-600 max-h-64 overflow-y-auto">
          <TabsContent value="overview" class="space-y-4">
            <p>
              Use this tab to run transmission clustering from an alignment that has already been generated elsewhere.
              The clustering uses single-linkage components: two samples are linked when their SNP distance is at or below the selected threshold. The results are an interactive transmission graph, a cluster table you can download as TSV (transmission_clusters.tsv), and a neighbour-joining tree from the same distances.
            </p>
            <p>
              SNP distances are computed from aligned columns. Positions with gaps, Ns, or ambiguity codes in either
              sample are skipped. U is treated as T.
            </p>
          </TabsContent>

          <TabsContent value="inputs">
            <dl class="space-y-3">
              <div>
                <dt class="font-medium text-gray-900">Alignment</dt>
                <dd class="ml-4">Upload an aligned FASTA file, plain or gzip-compressed (.gz), such as the alignment downloaded from the Alignment tab. Files ending in .aln are accepted when their content is FASTA-formatted. If it was saved in several parts, join them into one file first.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">SNP threshold</dt>
                <dd class="ml-4">Maximum pairwise SNP distance for two samples to be connected in the transmission graph. From 1 to 1000; by default, 20.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Metadata</dt>
                <dd class="ml-4">Optionally drop or select one CSV file with ID, date (yyyy-mm-dd), and location columns; IDs are matched to sample names, ignoring sequence file extensions. Dates show timelines and, with Enable location matching ticked, clusters are also split by location.</dd>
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
import { Collapsible, CollapsibleContent, CollapsibleTrigger } from "@/components/ui/collapsible";
import { Tabs, TabsContent, TabsList, TabsTrigger } from "@/components/ui/tabs";

export default defineComponent({
  name: "TransmissionHelpCollapsible",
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
