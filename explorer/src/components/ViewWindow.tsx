import { useMemo } from 'react';
import type { Dataset } from '../data/schema';
import { FIELD_LABELS } from '../data/schema';
import { ageSpec, categoricalSpec, CMAPS, geneSpec } from '../data/colors';
import type { CmapName } from '../data/colors';
import UmapPlot from './UmapPlot';
import type { ViewSync } from './UmapPlot';
import Legend from './Legend';

export interface Win { id: number; view: string; cmap: CmapName; scope: string }
/** view encoding: "m:<field>" (metadata, incl. m:age_weeks) or "g:<gene index>" */

interface Props {
  ds: Dataset;
  coords: Float32Array;
  mask: Uint8Array;
  win: Win;
  codes: Uint8Array | undefined;
  geneList: number[];
  metaFields: string[];
  hasAge: boolean;
  groups: string[];
  selected: number[];
  sync?: ViewSync;
  resetSignal: number;
  onChange: (patch: Partial<Win>) => void;
  onClose?: () => void;
  onHover: (i: number | null, x: number, y: number) => void;
  onSelect: (idx: number[]) => void;
}

export default function ViewWindow(p: Props) {
  const { ds, win } = p;
  const isGene = win.view.startsWith('g:');
  const geneIdx = isGene ? Number(win.view.slice(2)) : -1;
  const field = isGene ? 'condition' : win.view.slice(2);
  const continuous = isGene || field === 'age_weeks';

  const scopeMask = useMemo(() => {
    if (win.scope === 'all') return p.mask;
    const m = new Uint8Array(p.mask.length);
    for (let i = 0; i < m.length; i++) m[i] = p.mask[i] && ds.cells[i].condition === win.scope ? 1 : 0;
    return m;
  }, [p.mask, win.scope, ds.cells]);

  const waiting = isGene && !p.codes;
  const spec = useMemo(() => {
    if (isGene && p.codes) return geneSpec(p.codes, scopeMask, ds.manifest, ds.genes[geneIdx].symbol, win.cmap);
    if (field === 'age_weeks') return ageSpec(ds.cells, scopeMask, win.cmap);
    return categoricalSpec(ds.cells, field, scopeMask, FIELD_LABELS[field] ?? field);
  }, [isGene, p.codes, scopeMask, ds, geneIdx, field, win.cmap]);

  return (
    <div className="win">
      <div className="win-head">
        <select value={win.view} onChange={(e) => p.onChange({ view: e.target.value })} aria-label="Window content">
          <optgroup label="Metadata">
            {p.metaFields.map((f) => <option key={f} value={`m:${f}`}>{FIELD_LABELS[f] ?? f}</option>)}
            {p.hasAge && <option value="m:age_weeks">Age (weeks)</option>}
          </optgroup>
          {p.geneList.length > 0 && (
            <optgroup label="Genes (selected)">
              {p.geneList.map((g) => <option key={g} value={`g:${g}`}>{ds.genes[g].symbol}</option>)}
            </optgroup>
          )}
        </select>
        {continuous && (
          <select value={win.cmap} onChange={(e) => p.onChange({ cmap: e.target.value as CmapName })} aria-label="Colormap">
            {(Object.keys(CMAPS) as CmapName[]).map((c) => <option key={c} value={c}>{c}</option>)}
          </select>
        )}
        <select value={win.scope} onChange={(e) => p.onChange({ scope: e.target.value })} aria-label="Cells shown in this window">
          <option value="all">All cells</option>
          {p.groups.map((g) => <option key={g} value={g}>{g} only</option>)}
        </select>
        {p.onClose && <button className="x" onClick={p.onClose} aria-label="Close window" title="Close window">×</button>}
      </div>
      <div className="win-body">
        <UmapPlot coords={p.coords} spec={spec} mask={scopeMask} selected={p.selected} onHover={p.onHover}
          onSelect={p.onSelect} sync={p.sync} resetSignal={p.resetSignal} />
        {waiting && <div className="gene-hint">Loading {ds.genes[geneIdx].symbol}…</div>}
        <Legend spec={spec} />
      </div>
    </div>
  );
}
