<template>
  <div
    v-bind="getRootProps()"
    :class="[
      'p-3 rounded-md border flex items-center justify-center gap-2 text-sm text-gray-500 cursor-pointer',
      isDragActive ? 'border-gray-400 bg-gray-50' : 'border-gray-200 bg-white hover:border-gray-400',
    ]"
  >
    <input v-bind="getInputProps()" />
    <FileUp class="w-4 h-4 shrink-0" />
    <span v-if="isDragActive">Drop the metadata CSV here ...</span>
    <span v-else-if="fileName" class="font-mono truncate">{{ fileName }}</span>
    <span v-else>Drop or click to upload a <b>metadata CSV</b></span>
  </div>
</template>

<script lang="ts">
import { defineComponent, PropType } from "vue";
import { useDropzone } from "vue3-dropzone";
import { FileUp } from "@lucide/vue";

// The transmission metadata CSV (ID, date, location): one file, dropped or chosen.
export default defineComponent({
  name: "MetadataDropzone",
  components: { FileUp },
  props: {
    fileName: { type: String as PropType<string | null>, default: null },
  },
  emits: {
    select: (file: File) => file instanceof File,
    reject: (message: string) => typeof message === "string",
  },
  setup(_props, { emit }) {
    const { getRootProps, getInputProps, isDragActive } = useDropzone({
      accept: [".csv"],
      multiple: false,
      onDrop: (accepted: File[], rejected: unknown[]) => {
        if (accepted[0]) {
          emit("select", accepted[0]);
        } else if (rejected.length > 0) {
          emit("reject", "The metadata must be a single .csv file.");
        }
      },
    });
    return { getRootProps, getInputProps, isDragActive };
  },
});
</script>
