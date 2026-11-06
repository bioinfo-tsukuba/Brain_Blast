import type { Cell } from './schema';

export interface Filters {
  /** field -> allowed values (OR within a field). Empty/missing = no restriction. AND across fields. */
  cat: Record<string, string[]>;
  age: [number, number] | null;
}

export const emptyFilters = (): Filters => ({ cat: {}, age: null });

/** Returns visibility mask (1 = visible). Cell order/indices are never changed. */
export function computeMask(cells: Cell[], f: Filters): Uint8Array {
  const out = new Uint8Array(cells.length);
  const active = Object.entries(f.cat).filter(([, v]) => v.length > 0).map(([k, v]) => [k, new Set(v)] as const);
  for (let i = 0; i < cells.length; i++) {
    const c = cells[i] as unknown as Record<string, unknown>;
    let ok = true;
    for (const [k, set] of active) {
      if (!set.has(String(c[k] ?? 'Unknown'))) { ok = false; break; }
    }
    if (ok && f.age) {
      const a = cells[i].age_weeks;
      if (a == null || a < f.age[0] || a > f.age[1]) ok = false;
    }
    out[i] = ok ? 1 : 0;
  }
  return out;
}

export function distinct(cells: Cell[], field: string): string[] {
  const m = new Map<string, number>();
  for (const c of cells) {
    const v = String((c as unknown as Record<string, unknown>)[field] ?? 'Unknown');
    m.set(v, (m.get(v) ?? 0) + 1);
  }
  return [...m.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0], undefined, { numeric: true })).map(([k]) => k);
}

export function hasField(cells: Cell[], field: string): boolean {
  return cells.some((c) => (c as unknown as Record<string, unknown>)[field] != null);
}
