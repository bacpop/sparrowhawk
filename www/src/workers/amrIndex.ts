import { gunzipSync } from "fflate";
import { loadAssetBytes } from "@/platform/files";
import type { AmrDetector } from "@/pkg_amr";

export const AMR_INDEX_FILE_NAME = "amrfinderplus_2026-05-15.1_dna_k23_amr-stress-virulence.amridx.gz";

export async function createAmrDetector(wasm: typeof import("@/pkg_amr")): Promise<AmrDetector> {
    let compressed: Uint8Array;
    try {
        compressed = await loadAssetBytes(AMR_INDEX_FILE_NAME);
    } catch (error) {
        // The details go to the console; the page maps "index" to its own message.
        console.error("Failed to load the AMR index", error);
        throw new Error("index", { cause: error });
    }
    return new wasm.AmrDetector(gunzipSync(compressed));
}
