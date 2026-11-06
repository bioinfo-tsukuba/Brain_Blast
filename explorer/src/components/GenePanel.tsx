import { useMemo, useState } from 'react';
import type { Gene } from '../data/schema';

const MARKERS = ['P2ry12', 'Tmem119', 'Cx3cr1', 'Hexb', 'Trem2', 'Apoe', 'Cst7', 'Cd68', 'Itgax', 'Lpl', 'Spp1', 'Gpnmb', 'Csf1r', 'Tyrobp'];

interface Props {
  genes: Gene[];
  list: number[];
  shown: Set<number>;
  loading: boolean;
  error: string | null;
  onShow: (i: number) => void;     // add to list and display in a window
  onSetList: (l: number[]) => void;
  onRemove: (i: number) => void;
}

export default function GenePanel({ genes, list, shown, loading, error, onShow, onSetList, onRemove }: Props) {
  const [q, setQ] = useState('');
  const [n, setN] = useState(20);
  const hasVar = genes.some((g) => g.var_input != null);
  const matches = useMemo(() => {
    const s = q.trim().toLowerCase();
    if (!s) return [];
    const out: number[] = [];
    for (let i = 0; i < genes.length && out.length < 20; i++)
      if (genes[i].symbol.toLowerCase().includes(s) || genes[i].gene_id.toLowerCase().includes(s)) out.push(i);
    return out;
  }, [q, genes]);
  const top = (key: 'var_input' | 'detected_fraction' | 'mean_input') => {
    const k = Math.max(1, Math.min(100, n));
    onSetList(genes.map((g, i) => [i, (g[key] ?? -Infinity) as number] as const).sort((a, b) => b[1] - a[1]).slice(0, k).map(([i]) => i));
  };
  const markers = () => onSetList(MARKERS.map((s) => genes.findIndex((g) => g.symbol === s)).filter((i) => i >= 0));
  return (
    <div className="genepanel">
      <h2>Genes</h2>
      <input type="search" placeholder={`Search ${genes.length.toLocaleString()} genes…`} value={q} onChange={(e) => setQ(e.target.value)} aria-label="Search genes" />
      {matches.length > 0 && (
        <ul className="gene-list" role="listbox">
          {matches.map((i) => (
            <li key={genes[i].gene_id}><button onClick={() => { onShow(i); setQ(''); }}>{genes[i].symbol}{genes[i].symbol !== genes[i].gene_id ? ` (${genes[i].gene_id})` : ''}</button></li>
          ))}
        </ul>
      )}
      {q && matches.length === 0 && <p className="note">No gene matches “{q}”.</p>}
      <div className="panels">
        <div className="note">Panels · top <input type="number" min={1} max={100} value={n} onChange={(e) => setN(Number(e.target.value))} aria-label="Panel size" /></div>
        <button onClick={() => top('var_input')} disabled={!hasVar}>Most variable</button>
        <button onClick={() => top('detected_fraction')}>Most detected</button>
        <button onClick={() => top('mean_input')}>Highest mean</button>
        <button onClick={markers}>Microglia markers</button>
      </div>
      {loading && <p className="note" role="status">Loading…</p>}
      {error && <p className="warn" role="alert">{error}</p>}
      <div className="sel-head"><span>Selected ({list.length})</span>{list.length > 0 && <button onClick={() => onSetList([])}>clear</button>}</div>
      {list.length === 0 && <p className="note">Search a gene, or fill a panel. Click a gene to show it in a window (max 6).</p>}
      <ul className="sel-list">
        {list.map((i) => (
          <li key={i} className={shown.has(i) ? 'on' : ''}>
            <button className="name" onClick={() => onShow(i)} title="Show in a window">{genes[i].symbol}</button>
            <button className="rm" onClick={() => onRemove(i)} aria-label={`Remove ${genes[i].symbol}`}>×</button>
          </li>
        ))}
      </ul>
    </div>
  );
}
