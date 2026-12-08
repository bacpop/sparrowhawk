<template>
  <Collapsible v-model:open="isOpen" class="border border-gray-200 rounded-lg bg-white mb-4">
    <CollapsibleTrigger class="flex items-center justify-between w-full p-3 hover:bg-gray-50 rounded-lg">
      <div class="flex items-center gap-2">
        <HelpCircle class="w-4 h-4 text-gray-500" />
        <span class="font-medium text-sm">How to use Clustering</span>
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
          <TabsContent value="overview" class="space-y-3">
            <p>
                Using <a target="_blank" class="text-blue-500 underline" href="https://royalsocietypublishing.org/doi/10.1098/rstb.2021.0237">mandrake</a>, build a two-dimensional stochastic cluster embedding from aligned sequences,
                accessory profiles, or a paired sketch database.
            </p>
            <p>
              Upload an alignment, a Roary-style accessory table, or a paired
              <code>.skm</code>/<code>.skd</code> sketch database. Mandrake builds sparse
              distances and calculates a two-dimensional stochastic cluster embedding locally.
            </p>
            <p>
              The embedding appears progressively. You can optionally provide a two-column
              sample-name/label TSV to colour the plot, run HDBSCAN on the final coordinates,
              and download the coordinates, names, or cluster labels.
            </p>

            <div>
              <p class="font-medium text-gray-900 mb-2">Example files</p>
              <p class="text-sm mb-1">
              <a href="https://github.com/bacpop/mandrake.rust/blob/main/tests/fixtures/gene_presence_absence.Rtab.gz" target="_blank" class="text-blue-600 hover:underline"><i>Streptococcus pneumoniae</i> accessory matrix</a>
              </p>
              <ul class="list-disc list-inside space-y-1">
                <li>
                  <a href="https://github.com/bacpop/mandrake.rust/blob/main/tests/fixtures/sketches.skd" class="text-blue-600 hover:underline"><i>Streptococcus pneumoniae</i> .skd</a>
                </li>
                <li>
                  <a href="https://github.com/bacpop/mandrake.rust/blob/main/tests/fixtures/sketches.skm" class="text-blue-600 hover:underline"><i>Streptococcus pneumoniae</i> .skm</a>
                </li>
              </ul>
            </div>
          </TabsContent>
          <TabsContent value="parameters">
            <dl class="space-y-3">
              <div>
                <dt class="font-medium text-gray-900">Input formats</dt>
                <dd class="ml-4">FASTA inputs (.fa, .fasta, .fas, .fna, optionally gzipped) are treated as aligned sequences; Rtab/TSV inputs are accessory profiles. Sketch databases require both paired files (.skm and .skd).</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Sparsification</dt>
                <dd class="ml-4">Keep a fixed number of nearest neighbours per sample (by default 15; 0 keeps every pair), or retain distances strictly below a normalized threshold in (0, 1] (by default 0.5). Sketch databases support nearest neighbours only.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Sketch distance</dt>
                <dd class="ml-4">Core distance (needs at least two k-mer lengths in the database), or the Jaccard distance at one k-mer length read from the .skm file.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Perplexity</dt>
                <dd class="ml-4">Balances local against global structure; from 5 to 100, by default 30.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Maximum updates</dt>
                <dd class="ml-4">Number of stochastic updates; by default 1,000,000. Increase it for more samples.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Repulsion samples</dt>
                <dd class="ml-4">Repulsions per update; by default 5.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Learning rate</dt>
                <dd class="ml-4">Initial step size, which decreases linearly over the run; by default 1.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Use initial exaggeration</dt>
                <dd class="ml-4">Off by default; makes attraction four times stronger during the first 10% of updates.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">Add progress sounds</dt>
                <dd class="ml-4">Off by default; plays a tone pair for each embedding frame.</dd>
              </div>
              <div>
                <dt class="font-medium text-gray-900">HDBSCAN</dt>
                <dd class="ml-4">Optional fixed-preset clustering of the completed two-dimensional embedding; clustering failures are reported without discarding the embedding.</dd>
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
import { ChevronDown, HelpCircle } from "@lucide/vue";
import { Collapsible, CollapsibleContent, CollapsibleTrigger } from "@/components/ui/collapsible";
import { Tabs, TabsContent, TabsList, TabsTrigger } from "@/components/ui/tabs";

export default defineComponent({
  name: "MandrakeHelpCollapsible",
  components: {
    ChevronDown,
    HelpCircle,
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
