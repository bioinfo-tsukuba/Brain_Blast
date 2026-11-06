import { useMemo } from 'react';
import type { Cell } from '../data/schema';
import { FIELD_LABELS } from '../data/schema';
import type { Filters } from '../data/filters';
import { distinct, hasField } from '../data/filters';

interface Props { cells: Cell[]; filters: Filters; onChange: (f: Filters) => void }
const FIELDS = ['condition', 'sex', 'tissue', 'cluster', 'cell_type', 'genotype', 'gse_id', 'technology', 'sample_id'];

export default function FilterPanel({ cells, filters, onChange }: Props) {
  const fields = useMemo(() => FIELDS.filter((f) => hasField(cells, f)), [cells]);
  const values = useMemo(() => Object.fromEntries(fields.map((f) => [f, distinct(cells, f)])), [cells, fields]);
  const ages = useMemo(() => cells.map((c) => c.age_weeks).filter((a): a is number => a != null), [cells]);
  const lo = ages.length ? Math.min(...ages) : 0, hi = ages.length ? Math.max(...ages) : 0;
  const age = filters.age ?? [lo, hi];
  const toggle = (f: string, v: string) => {
    const cur = filters.cat[f] ?? [];
    const next = cur.includes(v) ? cur.filter((x) => x !== v) : [...cur, v];
    onChange({ ...filters, cat: { ...filters.cat, [f]: next } });
  };
  return (
    <div className="filters">
      <p className="note">AND across fields, OR within a field. No selection = all.</p>
      {fields.map((f) => (
        <details key={f} open={f === 'condition' || f === 'sex'}>
          <summary>{FIELD_LABELS[f] ?? f}{(filters.cat[f]?.length ?? 0) > 0 && <b> · {filters.cat[f].length}</b>}</summary>
          <div className={values[f].length > 12 ? 'chips scroll' : 'chips'}>
            {values[f].map((v) => (
              <label key={v}><input type="checkbox" checked={filters.cat[f]?.includes(v) ?? false} onChange={() => toggle(f, v)} /> {v}</label>
            ))}
          </div>
        </details>
      ))}
      {ages.length > 0 && (
        <details open>
          <summary>Age (weeks){filters.age && <b> · {age[0]}–{age[1]}</b>}</summary>
          <div className="age-row">
            <input type="number" aria-label="Minimum age weeks" value={age[0]} min={lo} max={hi}
              onChange={(e) => onChange({ ...filters, age: [Number(e.target.value), age[1]] })} />
            <span>–</span>
            <input type="number" aria-label="Maximum age weeks" value={age[1]} min={lo} max={hi}
              onChange={(e) => onChange({ ...filters, age: [age[0], Number(e.target.value)] })} />
            <button onClick={() => onChange({ ...filters, age: null })}>reset</button>
          </div>
          <p className="note">Cells without an age are hidden when an age range is set.</p>
        </details>
      )}
      <button className="clear" onClick={() => onChange({ cat: {}, age: null })}>Clear all filters</button>
    </div>
  );
}
