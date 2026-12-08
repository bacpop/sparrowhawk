import { gunzipSync } from "fflate";

/** `bytes`, decompressed when they start with the gzip magic (1f 8b): the file's name doesn't matter,
 *  as in every Rust reader of the site. */
export function gunzipIfGzipped(bytes: Uint8Array): Uint8Array {
    return bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b ? gunzipSync(bytes) : bytes;
}
