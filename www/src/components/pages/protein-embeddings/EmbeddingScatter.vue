<template>
  <div ref="plotElement" class="w-full" />
</template>

<script lang="ts">
import { defineComponent, onBeforeUnmount, onMounted, ref, watch } from "vue";
import { useResizeObserver } from "@vueuse/core";
// @ts-ignore - plotly.js-dist ships no types (same as KmerHistogram.vue)
import Plotly from "plotly.js-dist";
import type { SwissprotReference } from "@/components/pages/protein-embeddings/swissprotReference";

// Light-only on purpose: the app has no dark mode anywhere.
const SURFACE = "#fcfcfb";
const INK_PRIMARY = "#0b0b0b";
const INK_MUTED = "#898781";
const GRIDLINE = "#e1e0d9";
const AXIS = "#c3c2b7";

/**
 * Length is a magnitude, so the ramp is sequential: one hue, light to dark, never a rainbow.
 * Starts at step 250 rather than 100 because in a scatter the dot *is* the datum — a paler
 * step would be invisible against the surface.
 */
const LENGTH_RAMP: [number, string][] = [
  [0.0, "#86b6ef"],
  [0.333, "#3987e5"],
  [0.667, "#1c5cab"],
  [1.0, "#0d366b"],
];

/**
 * EC classes 1–7, then "No EC number". The categorical slots in fixed order, without blue,
 * which the user's length ramp uses. Validated against SURFACE for colour-vision deficiency;
 * four sit under 3:1 contrast, so each point's tooltip names its class.
 */
const EC_CLASS_COLOURS = ["#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647", INK_MUTED];
const NO_EC_CLASS = 7;

/** One trace per EC class, so the legend can hide a class. */
function referenceTraces(r: SwissprotReference): object[] {
  return r.classes.map((label, c) => {
    const x: number[] = [];
    const y: number[] = [];
    const text: string[] = [];
    const customdata: string[][] = [];
    for (let i = 0; i < r.class.length; i++) {
      if (r.class[i] !== c) continue;
      x.push(r.x[i]);
      y.push(r.y[i]);
      text.push(r.accession[i]);
      customdata.push([r.name[i], r.organism[i], r.ec[i] || "none"]);
    }
    return {
      type: "scattergl",
      mode: "markers",
      name: label,
      legendrank: c,
      x,
      y,
      text,
      customdata,
      hovertemplate: `<b>%{text}</b> %{customdata[0]}<br><i>%{customdata[1]}</i><br>EC %{customdata[2]} (${label})<extra>SwissProt</extra>`,
      // Context, not the data being read: smaller than the 8px spec and translucent, so
      // 10,000 of them do not bury the user's dots.
      marker: { size: 5, color: EC_CLASS_COLOURS[c], opacity: c === NO_EC_CLASS ? 0.3 : 0.6 },
    };
  });
}

export default defineComponent({
  name: "EmbeddingScatter",

  props: {
    /** Row-major [n, 2]. */
    coords: {
      type: Object as () => Float32Array,
      default: () => new Float32Array(0),
    },
    ids: {
      type: Array as () => string[],
      default: () => [],
    },
    /** Residues per protein — the colour channel. */
    lengths: {
      type: Array as () => number[],
      default: () => [],
    },
    /** SwissProt, drawn beneath the user's proteins; null until loaded, or if it failed. */
    reference: {
      type: Object as () => SwissprotReference | null,
      default: null,
    },
  },

  setup(props) {
    const plotElement = ref<HTMLDivElement | null>(null);

    function render(): void {
      const el = plotElement.value;
      const n = Math.floor(props.coords.length / 2);
      // The plot shows before any upload, with SwissProt alone.
      if (!el || (n === 0 && !props.reference)) return;

      const x = new Array<number>(n);
      const y = new Array<number>(n);
      for (let i = 0; i < n; i++) {
        x[i] = props.coords[i * 2];
        y[i] = props.coords[i * 2 + 1];
      }

      // Copies, not the props: Plotly writes into the arrays it is given, and a readonly
      // reactive proxy refuses every write with one console warning per index.
      const ids = Array.from(props.ids);
      const lengths = Array.from(props.lengths);

      const trace = {
        // WebGL, not SVG: a proteome is several thousand points.
        type: "scattergl",
        mode: "markers",
        name: "Your proteins",
        // The colour bar explains it; the legend lists the SwissProt classes only.
        showlegend: false,
        x,
        y,
        text: ids,
        customdata: lengths,
        hovertemplate: "<b>%{text}</b><br>%{customdata} aa<extra></extra>",
        marker: {
          size: 8,
          color: lengths,
          // Copied too: LENGTH_RAMP is module-level, so a mutation would outlive the plot.
          colorscale: LENGTH_RAMP.map((stop) => [...stop]),
          // The scale legend, and the only legend needed: there is one series.
          colorbar: {
            title: { text: "Length (aa)", font: { size: 11, color: INK_MUTED } },
            thickness: 10,
            outlinewidth: 0,
            tickfont: { size: 10, color: INK_MUTED },
          },
          // A surface-coloured ring, not a border: keeps overlapping dots legible.
          line: { color: SURFACE, width: 2 },
        },
      };

      // Tick values hidden on purpose: UMAP axes have no units, and showing them invites
      // reading distances off the plot.
      const axis = {
        zeroline: false,
        showticklabels: false,
        ticks: "" as const,
        showgrid: true,
        gridcolor: GRIDLINE,
        gridwidth: 1,
        linecolor: AXIS,
        linewidth: 1,
        title: { font: { size: 11, color: INK_MUTED } },
      };

      const layout = {
        // Includes the axis band and the legend, so the card never grows a nested scrollbar.
        height: 520,
        margin: { l: 48, r: 16, t: 8, b: 110 },
        paper_bgcolor: SURFACE,
        plot_bgcolor: SURFACE,
        font: { family: "IBM Plex Sans", color: INK_PRIMARY },
        showlegend: props.reference !== null,
        // Below the plot: the colour bar holds the right edge.
        legend: {
          orientation: "h",
          x: 0,
          y: -0.12,
          yanchor: "top",
          font: { size: 11, color: INK_MUTED },
          itemsizing: "constant",
        },
        // Keeps hidden classes and the zoom when results arrive.
        uirevision: "embedding-scatter",
        // Nearest-point, so an 8px dot need not be landed on dead centre.
        hovermode: "closest",
        xaxis: { ...axis, title: { ...axis.title, text: "UMAP 1" } },
        yaxis: { ...axis, title: { ...axis.title, text: "UMAP 2" }, scaleanchor: "x", scaleratio: 1 },
      };

      // The user's trace last, so it draws on top.
      const traces = props.reference ? referenceTraces(props.reference) : [];
      if (n > 0) traces.push(trace);
      Plotly.react(el, traces, layout, {
        displaylogo: false,
        responsive: false,
        modeBarButtonsToRemove: ["select2d", "lasso2d", "autoScale2d"],
      });
    }

    onMounted(render);
    // `Plotly.react` diffs rather than rebuilding the WebGL context.
    watch(() => [props.coords, props.ids, props.lengths, props.reference], render, { deep: false });

    useResizeObserver(plotElement, () => {
      if (plotElement.value) Plotly.Plots.resize(plotElement.value);
    });

    onBeforeUnmount(() => {
      // Plotly holds a WebGL context per plot; without this it outlives the component.
      if (plotElement.value) Plotly.purge(plotElement.value);
    });

    return { plotElement };
  },
});
</script>
