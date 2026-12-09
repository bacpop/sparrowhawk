import { computed, WritableComputedRef } from "vue";
import { useStore } from "vuex";
import type { Uploads } from "@/types";

/** A tab's uploaded files, kept in the store so they outlive the page, which remounts on every tab switch. */
export function useUploads<K extends keyof Uploads>(tab: K): WritableComputedRef<Uploads[K]> {
    const store = useStore();
    return computed({
        get: () => store.state.uploads[tab] as Uploads[K],
        set: (value: Uploads[K]) => store.commit("setUploads", { tab, value }),
    });
}
