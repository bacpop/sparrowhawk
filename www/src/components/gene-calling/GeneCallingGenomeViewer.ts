import React, { useEffect, useMemo, useState } from 'react';
import { createViewState, JBrowseApp } from '@jbrowse/react-app2';
import makeWorkerInstance from '@jbrowse/react-app2/esm/makeWorkerInstance';
import Plugin from '@jbrowse/core/Plugin';
import type PluginManager from '@jbrowse/core/PluginManager';

interface GeneCallingGenomeViewerProps {
    fileName: string;
    fastaUrl: string;
    faiUrl: string;
    gziUrl: string;
    gffUrl: string;
    csiUrl: string;
    heightPx?: number;
}

const AMR_COLOR = '#dc2626';
const GENE_COLOR = '#6b7280';

// JBrowse's own menu bar (File, Add, Tools, Help) is a static AppBar; the feature drawer's header is a
// sticky one, so it stays.
const HIDE_MENU_BAR = '.gene-calling-jbrowse .MuiAppBar-positionStatic { display: none; }';

// JBrowse sizes its layout to the window (height: 100vh on the app's root grid and on its main column),
// so in our fixed-height box the feature drawer and the views were clipped instead of scrolling. Each
// level fills the box instead: JBrowse's wrapper (inline, from its `all: initial`), the CSS baseline, the
// root grid, and the main column (the one holding the AppBar).
const FIT_TO_BOX = [
    '.gene-calling-jbrowse-box > div { display: block; height: 100%; }',
    '.gene-calling-jbrowse-box .MuiScopedCssBaseline-root { height: 100%; }',
    '.gene-calling-jbrowse-box .MuiScopedCssBaseline-root > div { height: 100%; }',
    '.gene-calling-jbrowse-box .MuiScopedCssBaseline-root > div > div:has(> .MuiAppBar-root) { height: 100%; }',
].join('\n');

function getFeatureValue(feature: any, key: string): string {
    if (!feature) return '';
    const lower = key.toLowerCase();
    if (typeof feature.get === 'function') {
        const direct = feature.get(key) ?? feature.get(lower);
        if (direct != null && direct !== '') return String(direct);
        const attrs = feature.get('attributes');
        if (attrs && typeof attrs === 'object') {
            const attr = attrs[key] ?? attrs[lower];
            if (attr != null && attr !== '') return String(attr);
        }
    }
    const data = feature.data ?? feature;
    if (data && typeof data === 'object') {
        const direct = data[key] ?? data[lower];
        if (direct != null && direct !== '') return String(direct);
        const attrs = data.attributes;
        if (attrs && typeof attrs === 'object') {
            const attr = attrs[key] ?? attrs[lower];
            if (attr != null && attr !== '') return String(attr);
        }
    }
    return '';
}

/** Colours genes with an AMR annotation; JBrowse outlines the selected feature itself. */
class GeneCallingJBrowsePlugin extends Plugin {
    name = 'GeneCallingJBrowsePlugin';

    install(pluginManager: PluginManager): void {
        pluginManager.jexl.addFunction('getGeneCallingColor', (feature: any) =>
            getFeatureValue(feature, 'amr_unit_label') ? AMR_COLOR : GENE_COLOR);
    }
}

/** The first sequence of a FASTA index: its name and length. */
async function fetchFirstFaiRef(faiUrl: string): Promise<{ refName: string; length: number }> {
    const res = await fetch(faiUrl);
    if (!res.ok) throw new Error(`Failed to fetch FAI: ${res.status} ${res.statusText}`);
    const line = (await res.text()).split(/\r?\n/).find((l) => l.trim());
    const [refName, lengthStr] = (line ?? '').split('\t');
    const length = Number(lengthStr);
    if (!refName || !Number.isFinite(length)) throw new Error('Invalid FAI format');
    return { refName, length };
}

function buildAssemblyConfig(props: GeneCallingGenomeViewerProps) {
    return {
        name: props.fileName,
        displayName: props.fileName,
        sequence: {
            type: 'ReferenceSequenceTrack',
            trackId: 'ReferenceSequenceTrack',
            adapter: {
                type: 'BgzipFastaAdapter',
                fastaLocation: { uri: props.fastaUrl },
                faiLocation: { uri: props.faiUrl },
                gziLocation: { uri: props.gziUrl },
            },
        },
    };
}

function buildGeneTrackConfig(props: GeneCallingGenomeViewerProps) {
    const labelJexl = ["Name", "gene", "locus_tag", "ID"].map(f => `get(feature,'${f}')`).join(' || ');
    return {
        type: 'FeatureTrack',
        trackId: 'gene_features',
        name: 'Genes',
        assemblyNames: [props.fileName],
        category: ['Annotations'],
        adapter: {
            type: 'Gff3TabixAdapter',
            gffGzLocation: { uri: props.gffUrl },
            index: {
                indexType: 'CSI',
                location: { uri: props.csiUrl },
            },
        },
        displays: [
            {
                displayId: 'gene_features-LinearBasicDisplay',
                id: 'gene_features-LinearBasicDisplay',
                type: 'LinearBasicDisplay',
                height: 280,
                renderer: {
                    type: 'SvgFeatureRenderer',
                    color1: 'jexl:getGeneCallingColor(feature)',
                    color2: 'jexl:getGeneCallingColor(feature)',
                    labels: { name: 'jexl:' + labelJexl },
                },
            },
        ],
        visible: true,
    };
}

function buildSessionConfig(fileName: string, refName: string, end: number, geneTrack: any) {
    return {
        name: 'Gene Calling session',
        views: [
            {
                type: 'LinearGenomeView',
                configuration: { header: { disable: true, hidden: true } },
                displayedRegions: [{ refName, start: 0, end, assemblyName: fileName }],
                tracks: [
                    {
                        id: geneTrack.trackId,
                        type: 'FeatureTrack',
                        configuration: geneTrack.trackId,
                        minimized: false,
                        visible: true,
                        // By reference to the track's display configuration: without one, JBrowse gives the
                        // display a default configuration, renderer colours included.
                        displays: [{ type: 'LinearBasicDisplay', configuration: geneTrack.displays[0].displayId }],
                    },
                ],
            },
        ],
    };
}

export function GeneCallingGenomeViewer(props: GeneCallingGenomeViewerProps) {
    const [viewState, setViewState] = useState<any>(null);
    const [error, setError] = useState<string | null>(null);
    const heightPx = props.heightPx ?? 600;

    const assemblyConfig = useMemo(() => buildAssemblyConfig(props), [props.fileName, props.fastaUrl, props.faiUrl, props.gziUrl]);
    const geneTrackConfig = useMemo(() => buildGeneTrackConfig(props), [props.fileName, props.gffUrl, props.csiUrl]);

    useEffect(() => {
        let cancelled = false;
        async function init() {
            try {
                setError(null);
                const first = await fetchFirstFaiRef(props.faiUrl);
                const sessionConfig = buildSessionConfig(props.fileName, first.refName, first.length, geneTrackConfig);
                const state = createViewState({
                    config: {
                        assemblies: [assemblyConfig],
                        tracks: [{ ...geneTrackConfig, visible: true }],
                        defaultSession: { ...sessionConfig, name: 'defaultSession' },
                    },
                    plugins: [GeneCallingJBrowsePlugin],
                    makeWorkerInstance,
                });
                if (!cancelled) setViewState(state);
            } catch (e: any) {
                if (!cancelled) setError(e?.message ?? String(e));
            }
        }
        init();
        return () => { cancelled = true; };
    }, [assemblyConfig, geneTrackConfig, props.fileName, props.faiUrl]);

    return React.createElement('div', { className: 'gene-calling-jbrowse', style: { width: '100%', border: '1px solid #d1d5db', borderRadius: 8, overflow: 'hidden' } },
        React.createElement('style', null, HIDE_MENU_BAR + '\n' + FIT_TO_BOX),
        error ? React.createElement('div', { style: { padding: 12, background: '#fef2f2', borderBottom: '1px solid #fecaca', color: '#991b1b' } }, error) : null,
        React.createElement('div', { className: 'gene-calling-jbrowse-box', style: { width: '100%', height: heightPx, overflow: 'hidden' } },
            viewState ? React.createElement(JBrowseApp, { viewState }) : React.createElement('div', { style: { padding: 12, color: '#6b7280' } }, 'Loading JBrowse...')
        )
    );
}
