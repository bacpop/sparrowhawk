const path = require("path");
const {defineConfig} = require('@vue/cli-service')

const WasmPackPlugin = require("@wasm-tool/wasm-pack-plugin");
const isElectronTarget = process.env.SPARROWHAWK_TARGET === "electron";

module.exports = defineConfig({
    publicPath: '/',
    outputDir: isElectronTarget ? 'dist-electron' : 'dist',
    transpileDependencies: true,
    configureWebpack: {
        experiments: {
            asyncWebAssembly: true,
        },

        // To fix fallback madness issue
        resolve: {
            fallback: {
                stream: require.resolve('stream-browserify'),
            }
        },

        // A whole-page reload after each rebuild. Each WasmPackPlugin only rebuilds its crate when that
        // crate's src/ or Cargo.toml changes, so front-end edits recompile webpack alone. Hot module
        // replacement stays off: the workers, the wasm instances, and the React roots don't survive it.
        devServer: {
            hot: false,
            liveReload: true,
            watchFiles: {
                paths: [],
            }
        },
    },
    chainWebpack: (config) => {
        // config
        //     .module
        //     .rule('eslint')
        //     .use('eslint-loader')
        //     .options({
        //         rules: {
        //             'vue/multi-word-component-names': 'off'
        //         }
        //     })

        // rust wasm bindgen https://github.com/rustwasm/wasm-bindgen
        config
            .plugin("wasm-pack_sphk")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/sparrowhawk-asm"),
                        // args: '-t wasm64-unknown-unknown',
                        // extraArgs: "--features wasm --release",
                        // extraArgs: "--features wasm",
//                        extraArgs: "--features wasm --target wasm64-unknown-unknown",
                        outDir: path.resolve(__dirname, "./src/pkg"),
                        // forceMode: "development",
                        forceMode: "production",
                    })
            )
            .end()

        config
            .plugin("wasm-pack_ska")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/ska.rust"),
                        // args: '-t wasm64-unknown-unknown',
//                        extraArgs: "--target wasm64-unknown-unknown",
                        outDir: path.resolve(__dirname, "./src/pkg_ska"),
                        // forceMode: "development",
                        forceMode: "production",
                    })
            )
            .end()

        config
            .plugin("wasm-pack_sketchlib")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/sketchlib.rust"),
                        // args: '-t wasm64-unknown-unknown',
//                        extraArgs: "--target wasm64-unknown-unknown",
                        outDir: path.resolve(__dirname, "./src/pkg_sketchlib"),
                        // forceMode: "development",
                        forceMode: "production",
                    })
            )
            .end()
            
            config
            .plugin("wasm-pack_orphos-bridge")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/orphos-bridge"),
                        outDir: path.resolve(__dirname, "./src/pkg_orphos-bridge"),
                        // forceMode: "development",
                        forceMode: "production",
                    })
            )
            .end()

        config
            .plugin("wasm-pack_deacon")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
//                        crateDirectory: path.resolve(__dirname, "../rust/deacon/deacon-web"),
                        crateDirectory: path.resolve(__dirname, "../rust/deacon-bridge"),
                        extraArgs: "--no-default-features",
                        outDir: path.resolve(__dirname, "./src/pkg_deacon"),
                        forceMode: "production",
                    })
            )
            .end()

        config
            .plugin("wasm-pack_amr")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/sparrowhawk-amr"),
                        outDir: path.resolve(__dirname, "./src/pkg_amr"),
                        forceMode: "production",
                    })
            )
            .end()

        config
            .plugin("wasm-pack_mandrake")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/mandrake"),
                        extraArgs: "--no-default-features --features wasm-sketchlib",
                        outDir: path.resolve(__dirname, "./src/pkg_mandrake"),
                        forceMode: "production",
                    })
            )
            .end()

            .plugin("wasm-pack_esm")
            .use(WasmPackPlugin)
            .init(
                (Plugin) =>
                    new Plugin({
                        crateDirectory: path.resolve(__dirname, "../rust/esm-bridge"),
                        outDir: path.resolve(__dirname, "./src/pkg_esm"),
                        forceMode: "production",
                    })
            )
            .end()

        config.module
            .rule("js")
            .exclude
            .add(/\.worker\.(js|ts)$/);

        config.module
            .rule("ts")
            .exclude
            .add(/\.worker\.ts$/);

        config.module
            .rule("worker")
            .test(/\.worker\.(js|ts)$/)
            .use("worker-loader")
            .loader("worker-loader")
            .options({
                filename: "js/[name].[contenthash].worker.js",    // This change is needed for having two binaries with identical name, but compiled for one wasm64 and the other wasm32
                chunkFilename: "js/[id].[contenthash].worker.js",
            })
            .end()
            .use("ts-loader")
            .loader("ts-loader")
            .options({
                transpileOnly: true
            })
            .end();

        config.plugin('define').tap((definitions) => {
            Object.assign(definitions[0], {
                __VUE_OPTIONS_API__: 'true',
                __VUE_PROD_DEVTOOLS__: 'false',
                __VUE_PROD_HYDRATION_MISMATCH_DETAILS__: 'false'
            })
            return definitions
        })
    },
})
