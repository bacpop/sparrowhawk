// Vue 3's essential rules and ESLint's recommended ones, over TypeScript parsing. No TypeScript rule
// set is enabled, as before; eslintRecommended only turns off the ESLint rules TypeScript already
// checks (such as no-undef, which cannot see type-only names like RequestInit).
import js from "@eslint/js";
import pluginVue from "eslint-plugin-vue";
import { defineConfigWithVueTs, vueTsConfigs } from "@vue/eslint-config-typescript";
import globals from "globals";

export default defineConfigWithVueTs(
    {
        // Generated: the wasm-pack packages, the wasm64 packages, and the builds.
        ignores: ["src/pkg*/", "public/pkg_wasm64/", "dist/", "dist-electron/"],
    },
    js.configs.recommended,
    pluginVue.configs["flat/essential"],
    vueTsConfigs.base,
    vueTsConfigs.eslintRecommended,
    {
        languageOptions: {
            globals: { ...globals.browser, ...globals.worker, ...globals.node },
        },
        rules: {
            "vue/no-reserved-component-names": "off",
            "vue/multi-word-component-names": "off",
        },
    },
    {
        // ESLint's own rule counts the parameter names of type signatures (defineEmits, function types).
        files: ["**/*.ts", "**/*.vue"],
        rules: {
            "no-unused-vars": "off",
            "@typescript-eslint/no-unused-vars": "error",
        },
    },
    {
        // The build configuration files are CommonJS.
        files: ["*.js"],
        languageOptions: { sourceType: "commonjs" },
    },
);
