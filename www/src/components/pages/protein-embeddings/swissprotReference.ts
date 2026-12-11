import { gunzipSync, strFromU8 } from "fflate";
import { loadAssetBytes } from "@/platform/files";

/**
 * Built by `train_umap reference` and staged by `rust/esm-bridge/scripts/stage_reference.sh`.
 * It is drawn with the UMAP encoder, so retraining the encoder means rebuilding it.
 */
export const SWISSPROT_REFERENCE_FILE_NAME = "esm2_swissprot_reference.json.gz";

/** A sample of SwissProt, embedded and projected offline with the site's own model and encoder. */
export interface SwissprotReference {
    /** EC class names, indexed by `class`. */
    classes: string[];
    x: number[];
    y: number[];
    accession: string[];
    name: string[];
    organism: string[];
    ec: string[];
    class: number[];
}

let pending: Promise<SwissprotReference> | null = null;

/**
 * Fetched once per page load; a failure is retried on the next call. Loaded on the main thread
 * and kept out of the store: it is static plot data, and 10,000-element arrays would be made
 * deeply reactive for nothing.
 */
export function loadSwissprotReference(): Promise<SwissprotReference> {
    if (!pending) {
        pending = loadAssetBytes(SWISSPROT_REFERENCE_FILE_NAME)
            .then((bytes) => JSON.parse(strFromU8(gunzipSync(bytes))) as SwissprotReference)
            .catch((error) => {
                pending = null;
                throw error;
            });
    }
    return pending;
}
