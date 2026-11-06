import type { Cell, Manifest } from './schema';
import { MISSING } from './schema';
import * as chroma from 'd3-scale-chromatic';

export const HIDDEN: [number, number, number, number] = [0, 0, 0, 0];
const hex = (h: string) => h;

const CAT = ['#4e79a7', '#f28e2b', '#59a14f', '#e15759', '#b07aa1', '#76b7b2', '#edc948', '#9c755f', '#ff9da7', '#bab0ac',
  '#1b9e77', '#7570b3', '#a6761d', '#666666'];
export const COND_COLORS: Record<string, string> = { WT: '#4e79a7', AD: '#e15759', 'Model 1': '#4e79a7', 'Model 2': '#e15759' };
export const CMAPS = {
  viridis: chroma.interpolateViridis, magma: chroma.interpolateMagma, plasma: chroma.interpolatePlasma,
  inferno: chroma.interpolateInferno, cividis: chroma.interpolateCividis, turbo: chroma.interpolateTurbo,
  YlOrBr: chroma.interpolateYlOrBr, Blues: chroma.interpolateBlues,
} as const;
export type CmapName = keyof typeof CMAPS;
export const DEFAULT_CMAP: CmapName = 'viridis';

const toHex = (c: string): string => {
  if (c.startsWith('#')) return c;
  const m = c.match(/\d+(\.\d+)?/g)!.slice(0, 3).map((v) => Math.round(Number(v)));
  return '#' + m.map((v) => v.toString(16).padStart(2, '0')).join('');
};
/** 10 colours spanning the whole colormap (low -> high). */
export function cmapColors(name: CmapName = DEFAULT_CMAP, n = 10): string[] {
  return Array.from({ length: n }, (_, b) => toHex(CMAPS[name](b / (n - 1))));
}
export const GRAY_UNDET = '#d9d9d9';
export const GRAY_MISSING = '#9a9a9a';
const AGE_BINS = 10;

export interface ColorSpec {
  /** per-cell palette index, hidden cells = palette.length-1 */
  idx: Uint16Array;
  palette: (string | [number, number, number, number])[];
  legend: { label: string; color: string; count?: number }[];
  title: string;
  note?: string;
  /** continuous colour ramp (gene deciles / age); legend[] then only holds the extra entries */
  ramp?: { colors: string[]; lo: string; hi: string };
}

function finish(idx: Uint16Array, mask: Uint8Array, pal: string[], legend: ColorSpec['legend'], title: string, note?: string, ramp?: ColorSpec['ramp']): ColorSpec {
  const hiddenIdx = pal.length;
  for (let i = 0; i < idx.length; i++) if (!mask[i]) idx[i] = hiddenIdx;
  return { idx, palette: [...pal.map(hex), HIDDEN], legend, title, note, ramp };
}

export function categoricalSpec(cells: Cell[], field: string, mask: Uint8Array, label: string): ColorSpec {
  const counts = new Map<string, number>();
  for (const c of cells) {
    const v = String((c as unknown as Record<string, unknown>)[field] ?? 'Unknown');
    counts.set(v, (counts.get(v) ?? 0) + 1);
  }
  const keys = [...counts.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0], undefined, { numeric: true })).map(([k]) => k);
  const top = keys.slice(0, CAT.length - 1);
  const topIdx = new Map(top.map((k, i) => [k, i]));
  const otherIdx = top.length;
  const colorOf = (k: string, i: number) => (field === 'condition' && COND_COLORS[k] ? COND_COLORS[k] : CAT[i]);
  const pal = top.map((k, i) => colorOf(k, i));
  const idx = new Uint16Array(cells.length);
  const vis = new Map<string, number>();
  cells.forEach((c, i) => {
    const v = String((c as unknown as Record<string, unknown>)[field] ?? 'Unknown');
    idx[i] = topIdx.get(v) ?? otherIdx;
    if (mask[i]) vis.set(v, (vis.get(v) ?? 0) + 1);
  });
  const legend = top.map((k, i) => ({ label: k, color: pal[i], count: vis.get(k) ?? 0 }));
  if (keys.length > top.length) {
    pal.push('#cccccc');
    legend.push({ label: `Other (${keys.length - top.length} values)`, color: '#cccccc',
      count: keys.slice(top.length).reduce((s, k) => s + (vis.get(k) ?? 0), 0) });
  }
  return finish(idx, mask, pal, legend, label, keys.length > top.length ? 'Legend truncated: high-cardinality field.' : undefined);
}

export function ageSpec(cells: Cell[], mask: Uint8Array, cmap: CmapName = DEFAULT_CMAP): ColorSpec {
  let lo = Infinity, hi = -Infinity;
  for (const c of cells) if (c.age_weeks != null) { lo = Math.min(lo, c.age_weeks); hi = Math.max(hi, c.age_weeks); }
  const idx = new Uint16Array(cells.length);
  cells.forEach((c, i) => {
    idx[i] = c.age_weeks == null ? AGE_BINS : Math.min(AGE_BINS - 1, Math.floor(((c.age_weeks - lo) / (hi - lo || 1)) * AGE_BINS));
  });
  const ramp = cmapColors(cmap);
  const pal = [...ramp, GRAY_MISSING];
  return finish(idx, mask, pal, [{ label: 'No age', color: GRAY_MISSING }], 'Age (weeks)',
    'Linear bins between min and max age (weeks).', { colors: ramp, lo: `${lo.toFixed(0)} w`, hi: `${hi.toFixed(0)} w` });
}

/** Gene decile colouring. Palette index == code for 0..10; 11 = missing; 12 = hidden. */
export function geneSpec(codes: Uint8Array, mask: Uint8Array, m: Manifest, symbol: string, cmap: CmapName = DEFAULT_CMAP): ColorSpec {
  const dp = m.expression.quantization === 'detected-positive';
  const ramp = cmapColors(cmap);
  const pal = [GRAY_UNDET, ...ramp, GRAY_MISSING];
  const idx = new Uint16Array(codes.length);
  for (let i = 0; i < codes.length; i++) idx[i] = codes[i] === MISSING ? 11 : codes[i];
  const legend: ColorSpec['legend'] = [];
  if (dp) legend.push({ label: 'Undetected', color: GRAY_UNDET });
  legend.push({ label: 'Missing', color: GRAY_MISSING });
  const note = dp
    ? `Deciles of detected (strictly positive) ${m.expression.source_layer} values, pooled over all displayed cells (WT+AD, one threshold set per gene). Conditional on detection; not continuous expression.`
    : `Deciles of all finite ${m.expression.source_layer} values pooled over all displayed cells (WT+AD). Zero is NOT interpreted as undetected.`;
  return finish(idx, mask, pal, legend, `${symbol} — ${dp ? 'detected-positive' : 'pooled-all'} decile`, note, { colors: ramp, lo: 'D1', hi: 'D10' });
}

/** Normalise embedding into [-1,1] with equal scale on both axes. */
export function normalizeXY(xy: Float32Array): Float32Array {
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (let i = 0; i < xy.length; i += 2) {
    x0 = Math.min(x0, xy[i]); x1 = Math.max(x1, xy[i]); y0 = Math.min(y0, xy[i + 1]); y1 = Math.max(y1, xy[i + 1]);
  }
  const s = Math.max(x1 - x0, y1 - y0) / 2 || 1, cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
  const out = new Float32Array(xy.length);
  for (let i = 0; i < xy.length; i += 2) { out[i] = (xy[i] - cx) / s; out[i + 1] = (xy[i + 1] - cy) / s; }
  return out;
}
