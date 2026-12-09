import type { WasmIndex } from "@/pkg_deacon";

interface FilterStats {
    readsIn: number;
    readsOut: number;
    basesIn: number;
    basesOut: number;
}

export class Depleter {
    worker: Worker;
    index: WasmIndex | null = null;
    wasm: typeof import("@/pkg_deacon") | null = null;
    wasmMemory: WebAssembly.Memory | null = null;

    constructor(worker: Worker) {
        this.worker = worker;
    }

    memoryBytes(): number | undefined {
        return this.wasmMemory ? this.wasmMemory.buffer.byteLength : undefined;
    }

    async loadIndex(file: File): Promise<void> {
        try {
            const wasm = await import("@/pkg_deacon");
            this.wasm = wasm;
            import("@/pkg_deacon/index_bg.wasm").then((m) => { this.wasmMemory = m.memory; });
            const buf = await file.arrayBuffer();
            // Free the old index first: wasm memory never shrinks, and two may not fit in 4 GiB.
            this.index?.free();
            this.index = null;
            this.index = new wasm.WasmIndex(new Uint8Array(buf));
            this.worker.postMessage({ indexLoaded: true, fileName: file.name, info: this.index.info() });
        } catch {
            this.worker.postMessage({ error: true, message: 'index' });
        }
    }

    async filterReads(file: File, revFile: File | null, deplete: boolean, abs_threshold: number, rel_threshold: number, sampleName: string): Promise<void> {
        const session = new this.wasm!.WasmFilterSession(this.index!, deplete, abs_threshold, rel_threshold);
        try {
            const t0 = performance.now();
            // Gzip and FASTA/FASTQ are told from the files' content; a pair is filtered pair by pair.
            session.filter(file, revFile);
            const stats: FilterStats = session.stats();
            const outputGzip = session.take_output1();
            const outputGzip2 = revFile ? session.take_output2() : null;

            const total   = stats.readsIn;
            const kept    = stats.readsOut;
            const removed = total - kept;

            this.worker.postMessage(
                { filtered: true, sampleName, total, kept, removed, outputGzip, outputGzip2,
                  fastq: session.is_fastq(),
                  elapsedMs: Math.round(performance.now() - t0),
                  wasmMemoryBytes: this.memoryBytes() },
                outputGzip2
                    ? [outputGzip.buffer, outputGzip2.buffer]
                    : [outputGzip.buffer]
            );
        } catch (error) {
            // Rust's errors arrive as strings; a wasm trap (such as running out of memory) as an Error.
            const message = error instanceof Error ? error.message : String(error);
            this.worker.postMessage({ error: true, sampleName, message });
        } finally {
            session.free();
        }
    }
}
