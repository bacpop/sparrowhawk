import { createAmrDetector } from "@/workers/amrIndex";
import { buildGeneCallingAmrTsv } from "@/amrTsv";
import { AmrDetectionResult, GeneMetadataMap } from "@/types";
import type { OrphosData } from "@/pkg_orphos-bridge";
import type { AmrDetector } from "@/pkg_amr";
interface CallResult {
    output_file: string;
    gene_count: number;
    sequence_count: number;
}

type OrphosModule = typeof import("@/pkg_orphos-bridge");

export class Caller {
    worker: Worker;
    wasm: OrphosModule | null;
    OrphosData: OrphosData | null;
    wasmPromise: Promise<OrphosModule>;
    amrDetector: AmrDetector | null;
    private amrDetectorPromise: Promise<AmrDetector> | null = null;
    wasmMemory: WebAssembly.Memory | null = null;
    amrWasmMemory: WebAssembly.Memory | null = null;

    constructor(worker: Worker) {
        this.worker = worker;
        this.OrphosData = null;
        this.amrDetector = null;
        this.wasm = null;
        this.wasmPromise = new Promise((resolve) => {
            import("@/pkg_orphos-bridge")
                .then((w) => {
                    this.wasm = w;
                    resolve(w);
                });
        });
        import("@/pkg_orphos-bridge/index_bg.wasm").then((m) => { this.wasmMemory = m.memory; });
    }

    waitForWasm(): Promise<OrphosModule> {
        return this.wasm ? Promise.resolve(this.wasm) : this.wasmPromise;
    }

    memoryBytes(): number | undefined {
        if (!this.wasmMemory) return undefined;
        return this.wasmMemory.buffer.byteLength + (this.amrWasmMemory?.buffer.byteLength ?? 0);
    }

    step(s: string, fileName: string): void {
        this.worker.postMessage({ geneCallingStep: s, fileName });
    }

    /** The AMR module and its index load on the first file with called genes, once per worker. */
    ensureAmrDetector(): Promise<AmrDetector> {
        if (this.amrDetector !== null) return Promise.resolve(this.amrDetector);
        if (this.amrDetectorPromise === null) {
            this.amrDetectorPromise = this.loadAmrDetector()
                .finally(() => { this.amrDetectorPromise = null; });
        }
        return this.amrDetectorPromise;
    }

    private async loadAmrDetector(): Promise<AmrDetector> {
        const [wasm, bg] = await Promise.all([import("@/pkg_amr"), import("@/pkg_amr/index_bg.wasm")]);
        wasm.init_panic_hook?.();
        this.amrWasmMemory = bg.memory;
        this.amrDetector = await createAmrDetector(wasm);
        return this.amrDetector;
    }

    async callGenes(fileName: string, input_file: File, metag: boolean, closed_ends: boolean, mask: boolean, tt: number, non_sd: boolean, min_gene_fraction: number, min_gene_group_fraction: number): Promise<void> {
        console.log("Starting gene calling for: " + fileName);
        const wasm = await this.waitForWasm();

        try {
            this.step('creating_interface', fileName);
            // Local: another file on this worker may start while this one awaits the AMR index.
            const orphos = wasm.OrphosData.new(metag, "gff", closed_ends, mask, non_sd, tt);
            this.OrphosData = orphos;

            this.step('reading_fasta', fileName);
            orphos.read_fasta(input_file);

            this.step('compressing_indexing', fileName);
            orphos.index_fasta();

            this.step('calling_genes', fileName);
            orphos.call_genes();
            this.step('genes_called', fileName);

            const geneMetadata = JSON.parse(orphos.get_gene_metadata_json()) as GeneMetadataMap;
            let amrResult: AmrDetectionResult | null = null;
            let amrTsv = "";
            let amrError: string | null = null;
            let results: CallResult;
            try {
                this.step('detecting_amr', fileName);
                const cdsFasta = orphos.get_cds_fasta();
                if (cdsFasta.trim().length > 0) {
                    const detector = await this.ensureAmrDetector();
                    const cdsBytes = new TextEncoder().encode(cdsFasta);
                    const amrJson = detector.detect_cds(
                        fileName,
                        cdsBytes,
                        min_gene_fraction,
                        min_gene_group_fraction
                    );
                    amrResult = JSON.parse(amrJson) as AmrDetectionResult;
                    amrTsv = buildGeneCallingAmrTsv(amrResult, geneMetadata);
                    this.step('writing_annotated_gff', fileName);
                    results = JSON.parse(orphos.get_annotated_results("gff", amrJson));
                } else {
                    this.step('writing_gff', fileName);
                    results = JSON.parse(orphos.get_results("gff"));
                }
            } catch (error) {
                amrError = error instanceof Error ? error.message : String(error);
                this.step('writing_gff', fileName);
                results = JSON.parse(orphos.get_results("gff"));
            }
            this.step('done', fileName);

            const fastaBgz = orphos.take_fasta_bgz();
            const fastaFai = orphos.take_fasta_fai();
            const fastaGzi = orphos.take_fasta_gzi();
            const gffBgz   = orphos.take_gff_bgz();
            const gffCsi   = orphos.take_gff_csi();

            this.worker.postMessage({
                fileName,
                output_file:    results.output_file,
                gene_count:     results.gene_count,
                sequence_count: results.sequence_count,
                fasta_bgz: fastaBgz,
                fasta_fai: fastaFai,
                fasta_gzi: fastaGzi,
                gff_bgz:   gffBgz,
                gff_csi:   gffCsi,
                gene_metadata: geneMetadata,
                amr_result: amrResult,
                amr_hit_count: amrResult ? amrResult.hits.length : 0,
                amr_tsv: amrTsv,
                amr_error: amrError,
                wasm_memory_bytes: this.memoryBytes(),
            }, [fastaBgz.buffer as ArrayBuffer, fastaFai.buffer as ArrayBuffer, fastaGzi.buffer as ArrayBuffer,
                gffBgz.buffer as ArrayBuffer, gffCsi.buffer as ArrayBuffer]);
        } catch (error) {
            const message = error instanceof Error ? error.message : String(error);
            this.worker.postMessage({ error: true, fileName, message: message || 'unknown' });
        }
    }

    resetAll(): void {
        this.OrphosData = null;
        // The AMR detector stays: it holds no per-run state, and reloading means 26 MB again.
    }
}
