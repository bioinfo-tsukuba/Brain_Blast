import { useEffect, useMemo, useState } from 'react';
import type { Dataset } from '../data/schema';
import { CATEGORICAL_FIELDS } from '../data/schema';
import { loadGeneCodes } from '../data/fetchData';
import { computeMask, emptyFilters, hasField } from '../data/filters';
import type { Filters } from '../data/filters';
import { DEFAULT_CMAP, normalizeXY } from '../data/colors';
import { newViewSync } from '../components/UmapPlot';
import ViewWindow from '../components/ViewWindow';
import type { Win } from '../components/ViewWindow';
import GenePanel from '../components/GenePanel';
import LayoutPanel, { gridTemplate } from '../components/LayoutPanel';
import { FIELD_LABELS } from '../data/schema';
import FilterPanel from '../components/FilterPanel';
import CellInspector from '../components/CellInspector';

const MAX_WINDOWS = 6;
let nextId = 1;
const mkWin = (view: string): Win => ({ id: nextId++, view, cmap: DEFAULT_CMAP, scope: 'all' });
const label = (c: number) => (c === 15 ? 'Missing' : c === 0 ? 'Undetected' : `D${c}`);

export default function Explore({ ds }: { ds: Dataset }) {
  const { cells, genes, manifest } = ds;
  const coords = useMemo(() => normalizeXY(ds.xy), [ds]);
  const metaFields = useMemo(() => CATEGORICAL_FIELDS.filter((f) => hasField(cells, f)) as string[], [cells]);
  const hasAge = hasField(cells, 'age_weeks');
  const [wins, setWins] = useState<Win[]>(() => [mkWin('m:condition')]);
  const [geneList, setGeneList] = useState<number[]>([]);
  const [geneData, setGeneData] = useState<Map<number, Uint8Array>>(new Map());
  const [geneState, setGeneState] = useState<{ loading: boolean; error: string | null }>({ loading: false, error: null });
  const [filters, setFilters] = useState<Filters>(emptyFilters());
  const [linked, setLinked] = useState(true);
  const [hover, setHover] = useState<{ i: number; x: number; y: number } | null>(null);
  const [selected, setSelected] = useState<number[]>([]);
  const [resetSignal, setResetSignal] = useState(0);
  const sync = useMemo(() => (linked ? newViewSync() : undefined), [linked]);

  const mask = useMemo(() => computeMask(cells, filters), [cells, filters]);
  const groups = useMemo(() => {
    const k = Object.keys(manifest.condition_counts);
    return ['WT', 'AD'].every((g) => k.includes(g)) ? ['WT', 'AD'] : k.slice(0, 2);
  }, [manifest]);

  const shownGenes = useMemo(() => [...new Set(wins.filter((w) => w.view.startsWith('g:')).map((w) => Number(w.view.slice(2))))], [wins]);

  // fetch the genes needed by open windows (stale requests are aborted)
  useEffect(() => {
    const need = shownGenes.filter((i) => !geneData.has(i));
    if (!need.length) return;
    const ac = new AbortController();
    setGeneState({ loading: true, error: null });
    Promise.all(need.map((i) => loadGeneCodes(ds, genes[i], ac.signal).then((c) => [i, c] as const)))
      .then((r) => { setGeneData((d) => { const m = new Map(d); r.forEach(([i, c]) => m.set(i, c)); return m; }); setGeneState({ loading: false, error: null }); })
      .catch((e: Error) => { if (e.name !== 'AbortError') setGeneState({ loading: false, error: `Could not load gene data: ${e.message}` }); });
    return () => ac.abort();
  }, [shownGenes, geneData, ds, genes]);

  const showGene = (i: number) => {
    setGeneList((l) => (l.includes(i) ? l : [...l, i]));
    setWins((ws) => {
      if (ws.some((w) => w.view === `g:${i}`)) return ws;
      if (ws.length < MAX_WINDOWS) return [...ws, mkWin(`g:${i}`)];
      const k = ws.map((w) => w.view.startsWith('g:')).lastIndexOf(true);
      const at = k >= 0 ? k : ws.length - 1;
      return ws.map((w, j) => (j === at ? { ...w, view: `g:${i}` } : w));
    });
  };
  const removeGene = (i: number) => {
    setGeneList((l) => l.filter((x) => x !== i));
    setWins((ws) => ws.map((w) => (w.view === `g:${i}` ? { ...w, view: 'm:condition' } : w)));
  };
  const setList = (l: number[]) => {
    setGeneList(l);
    setWins((ws) => ws.map((w) => (w.view.startsWith('g:') && !l.includes(Number(w.view.slice(2))) ? { ...w, view: 'm:condition' } : w)));
  };
  const addWindow = () => setWins((ws) => {
    if (ws.length >= MAX_WINDOWS) return ws;
    const used = new Set(ws.map((w) => w.view));
    const next = [...metaFields.map((f) => `m:${f}`), ...(hasAge ? ['m:age_weeks'] : [])].find((v) => !used.has(v)) ?? 'm:condition';
    return [...ws, mkWin(next)];
  });
  const patchWin = (id: number, patch: Partial<Win>) => {
    if (patch.view?.startsWith('g:')) {
      const g = Number(patch.view.slice(2));
      setGeneList((l) => (l.includes(g) ? l : [...l, g]));
    }
    setWins((ws) => ws.map((w) => (w.id === id ? { ...w, ...patch } : w)));
  };

  const swapWins = (a: number, b: number) => setWins((ws) => {
    const i = ws.findIndex((w) => w.id === a), j = ws.findIndex((w) => w.id === b);
    if (i < 0 || j < 0 || i === j) return ws;
    const c = ws.slice(); [c[i], c[j]] = [c[j], c[i]]; return c;
  });
  const winLabel = (w: Win) => (w.view.startsWith('g:') ? genes[Number(w.view.slice(2))].symbol
    : w.view === 'm:age_weeks' ? 'Age' : FIELD_LABELS[w.view.slice(2)] ?? w.view.slice(2));

  const counts = useMemo(() => {
    let vis = 0; const per: Record<string, number> = {};
    for (let i = 0; i < mask.length; i++) if (mask[i]) { vis++; per[cells[i].condition] = (per[cells[i].condition] ?? 0) + 1; }
    return { vis, per };
  }, [mask, cells]);

  const selSummary = useMemo(() => {
    if (selected.length < 2) return null;
    const c: Record<string, number> = {}, t: Record<string, number> = {}; const ages: number[] = [];
    for (const i of selected) {
      c[cells[i].condition] = (c[cells[i].condition] ?? 0) + 1;
      const ct = cells[i].cell_type ?? 'Unknown'; t[ct] = (t[ct] ?? 0) + 1;
      if (cells[i].age_weeks != null) ages.push(cells[i].age_weeks!);
    }
    return { c, t, ageRange: ages.length ? [Math.min(...ages), Math.max(...ages)] : null };
  }, [selected, cells]);

  const hovered = hover ? cells[hover.i] : null;
  const pinned = selected.length === 1 ? selected[0] : null;
  const onHover = (i: number | null, x: number, y: number) => setHover(i == null ? null : { i, x, y });
  const geneRows = (i: number) => shownGenes.filter((g) => geneData.has(g)).map((g) => ({ g, code: geneData.get(g)![i] }));
  const n = wins.length;

  return (
    <div className="explore">
      <aside className="panel left">
        <section>
          <h2>Filters</h2>
          <FilterPanel cells={cells} filters={filters} onChange={setFilters} />
        </section>
        {pinned != null && (
          <CellInspector cell={cells[pinned]} visible={!!mask[pinned]} extra={geneRows(pinned).map((r) => [genes[r.g].symbol, label(r.code)])} />
        )}
        {selSummary && (
          <div className="inspector"><h3>{selected.length} cells selected</h3>
            <p>{Object.entries(selSummary.c).map(([k, v]) => `${k}: ${v}`).join(' · ')}</p>
            {selSummary.ageRange && <p>Age {selSummary.ageRange[0]}–{selSummary.ageRange[1]} weeks</p>}
            <p>{Object.entries(selSummary.t).sort((a, b) => b[1] - a[1]).slice(0, 5).map(([k, v]) => `${k}: ${v}`).join(' · ')}</p>
          </div>
        )}
      </aside>

      <main className="center">
        <div className="toolbar">
          <span className="count"><b>{cells.length.toLocaleString()}</b> cells · {groups.map((g) => `${g} ${(manifest.condition_counts[g] ?? 0).toLocaleString()}`).join(' · ')}</span>
          <span className="count">visible <b>{counts.vis.toLocaleString()}</b>{groups.map((g) => ` · ${g} ${(counts.per[g] ?? 0).toLocaleString()}`).join('')}</span>
          <span className="count">selected <b>{selected.length}</b></span>
          <span className="spacer" />
          <button onClick={addWindow} disabled={n >= MAX_WINDOWS}>+ Window ({n}/{MAX_WINDOWS})</button>
          <label><input type="checkbox" checked={linked} onChange={(e) => setLinked(e.target.checked)} /> Link zoom/pan</label>
          <button onClick={() => setResetSignal((s) => s + 1)}>Reset view</button>
          <button onClick={() => setSelected([])} disabled={!selected.length}>Clear selection</button>
        </div>
        {counts.vis === 0 && <div className="empty" role="status">No cells match the current filters.</div>}
        <div className="grid" style={{ gridTemplateColumns: gridTemplate(n).columns, gridTemplateRows: gridTemplate(n).rows }}>
          {wins.map((w) => (
            <ViewWindow key={`${w.id}-${linked}`} ds={ds} coords={coords} mask={mask} win={w}
              codes={w.view.startsWith('g:') ? geneData.get(Number(w.view.slice(2))) : undefined}
              geneList={geneList} metaFields={metaFields} hasAge={hasAge} groups={groups}
              selected={selected} sync={sync} resetSignal={resetSignal}
              onChange={(p) => patchWin(w.id, p)} onClose={n > 1 ? () => setWins((ws) => ws.filter((x) => x.id !== w.id)) : undefined}
              onHover={onHover} onSelect={setSelected} />
          ))}
        </div>
        <div className="axes-note">UMAP 1 / UMAP 2 are shown axisless. {manifest.embedding.name}. Distances are not quantitatively comparable.</div>
        <div className="caption"><b>Method:</b> gene colours are 4-bit deciles of <code>{manifest.expression.source_layer}</code> ({manifest.expression.quantization}), pooled across all displayed WT+AD cells (one threshold set per gene, shared by every window); not continuous expression.
          Pan: drag · zoom: wheel · lasso: Shift+drag · pin: click.</div>
        {hovered && hover && (
          <div className="tooltip" style={{ left: hover.x + 12, top: hover.y + 12 }}>
            <div><b>{hovered.cell_id}</b></div>
            <div>sample {hovered.sample_id ?? '—'} · {hovered.condition}</div>
            <div>age {hovered.age_weeks ?? '—'} w · sex {hovered.sex ?? '—'} · cluster {hovered.cluster ?? '—'}</div>
            {geneRows(hover.i).map((r) => <div key={r.g}>{genes[r.g].symbol}: {label(r.code)}</div>)}
          </div>
        )}
      </main>

      <aside className="panel right">
        <GenePanel genes={genes} list={geneList} shown={new Set(shownGenes)} loading={geneState.loading} error={geneState.error}
          onShow={showGene} onSetList={setList} onRemove={removeGene} />
        <LayoutPanel items={wins.map((w) => ({ id: w.id, label: winLabel(w) }))} onSwap={swapWins} />
      </aside>
    </div>
  );
}
