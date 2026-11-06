import { useMemo, useState } from 'react';
import type { Gene } from '../data/schema';

interface Props { genes: Gene[]; value: number | null; onChange: (i: number | null) => void; presets?: string[] }

export default function GeneSearch({ genes, value, onChange, presets = [] }: Props) {
  const [q, setQ] = useState('');
  const matches = useMemo(() => {
    const s = q.trim().toLowerCase();
    if (!s) return [];
    const out: number[] = [];
    for (let i = 0; i < genes.length && out.length < 30; i++) {
      if (genes[i].symbol.toLowerCase().includes(s) || genes[i].gene_id.toLowerCase().includes(s)) out.push(i);
    }
    return out;
  }, [q, genes]);
  const dupSymbols = useMemo(() => {
    const c = new Map<string, number>();
    genes.forEach((g) => c.set(g.symbol, (c.get(g.symbol) ?? 0) + 1));
    return new Set([...c].filter(([, n]) => n > 1).map(([k]) => k));
  }, [genes]);
  const label = (g: Gene) => (dupSymbols.has(g.symbol) ? `${g.symbol} (${g.gene_id})` : g.symbol);
  const presetIdx = presets.map((s) => genes.findIndex((g) => g.symbol === s)).filter((i) => i >= 0);
  return (
    <div className="gene-search">
      <input type="search" placeholder={`Search ${genes.length.toLocaleString()} genes…`} value={q} onChange={(e) => setQ(e.target.value)} aria-label="Search genes" />
      {matches.length > 0 && (
        <ul role="listbox" className="gene-list">
          {matches.map((i) => (
            <li key={genes[i].gene_id}>
              <button onClick={() => { onChange(i); setQ(''); }} className={i === value ? 'on' : ''}>{label(genes[i])}</button>
            </li>
          ))}
        </ul>
      )}
      {q && matches.length === 0 && <p className="note">No gene matches “{q}”.</p>}
      {presetIdx.length > 0 && (
        <div className="presets">{presetIdx.map((i) => <button key={i} onClick={() => onChange(i)}>{genes[i].symbol}</button>)}</div>
      )}
      {value != null && <p className="note">Selected: <b>{label(genes[value])}</b>
        {genes[value].detected_fraction != null && <> · detected in {(genes[value].detected_fraction! * 100).toFixed(1)}% of cells</>}</p>}
    </div>
  );
}
