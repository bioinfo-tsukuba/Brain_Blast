import { describe, expect, it } from 'vitest';
import { decodeGene, geneStride, LruCache, packGene } from '../data/decodeNibbles';
import { computeMask, emptyFilters } from '../data/filters';
import { categoricalSpec, geneSpec } from '../data/colors';
import type { Cell, Manifest } from '../data/schema';

const cell = (o: Partial<Cell>): Cell => ({ cell_id: 'x', original_cell_id: null, condition: 'WT', sample_id: 's', age_weeks: 10, sex: 'Male',
  tissue: null, gse_id: null, technology: null, cell_type: null, cluster: null, genotype: null, ...o });

describe('nibble decoding', () => {
  for (const n of [1, 2, 3, 10, 33]) {
    it(`round-trips N=${n} with all codes`, () => {
      const codes = Array.from({ length: n }, (_, i) => [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15][i % 12]);
      const packed = packGene(codes);
      expect(packed.length).toBe(geneStride(n));
      expect(Array.from(decodeGene(packed, 0, n))).toEqual(codes);
    });
  }
  it('nibble order: even=low, odd=high', () => expect(packGene([3, 5])[0]).toBe(3 | (5 << 4)));
  it('chunk boundaries: second gene in a chunk', () => {
    const a = [1, 2, 3], b = [10, 15, 0];
    const chunk = new Uint8Array([...packGene(a), ...packGene(b)]);
    expect(Array.from(decodeGene(chunk, 1, 3))).toEqual(b);
    expect(Array.from(decodeGene(chunk, 0, 3))).toEqual(a);
  });
  it('rejects reserved codes and short chunks', () => {
    expect(() => packGene([11])).toThrow();
    expect(() => decodeGene(new Uint8Array(1), 1, 4)).toThrow();
  });
  it('LRU evicts oldest', () => {
    const c = new LruCache<number>(2); c.set('a', 1); c.set('b', 2); c.get('a'); c.set('c', 3);
    expect(c.get('b')).toBeUndefined(); expect(c.get('a')).toBe(1);
  });
});

describe('filters', () => {
  const cells = [cell({ condition: 'WT', sex: 'Male' }), cell({ condition: 'AD', sex: 'Female', age_weeks: null }), cell({ condition: 'AD', sex: 'Male', age_weeks: 30 })];
  it('AND across fields, OR within', () => {
    const f = { ...emptyFilters(), cat: { condition: ['AD', 'WT'], sex: ['Male'] } };
    expect(Array.from(computeMask(cells, f))).toEqual([1, 0, 1]);
  });
  it('age range hides null ages', () => {
    expect(Array.from(computeMask(cells, { cat: {}, age: [0, 20] }))).toEqual([1, 0, 0]);
  });
});

describe('colour specs', () => {
  const m = { expression: { source_layer: 'raw', quantization: 'detected-positive' } } as unknown as Manifest;
  it('gene colours depend only on code, not on the mask or condition (shared scale)', () => {
    const codes = new Uint8Array([0, 5, 10, 15]);
    const all = geneSpec(codes, new Uint8Array([1, 1, 1, 1]), m, 'G');
    const wtOnly = geneSpec(codes, new Uint8Array([1, 0, 1, 0]), m, 'G');
    expect(wtOnly.palette).toEqual(all.palette);
    expect(wtOnly.idx[0]).toBe(all.idx[0]); expect(wtOnly.idx[2]).toBe(all.idx[2]);
    expect(wtOnly.idx[1]).toBe(all.palette.length - 1); // hidden
  });
  it('pooled-all legend has no Undetected entry', () => {
    const s = geneSpec(new Uint8Array([1]), new Uint8Array([1]), { expression: { source_layer: 'R2', quantization: 'pooled-all' } } as any, 'G');
    expect(s.legend.some((l) => l.label === 'Undetected')).toBe(false);
  });
  it('categorical legend counts visible cells', () => {
    const s = categoricalSpec([cell({}), cell({ condition: 'AD' })], 'condition', new Uint8Array([1, 0]), 'c');
    expect(s.legend.find((l) => l.label === 'AD')?.count).toBe(0);
  });
});

import { cmapColors, CMAPS, ageSpec } from '../data/colors';
describe('colormaps', () => {
  it('every colormap yields 10 distinct hex colours', () => {
    for (const k of Object.keys(CMAPS) as (keyof typeof CMAPS)[]) {
      const c = cmapColors(k);
      expect(c).toHaveLength(10);
      c.forEach((x) => expect(x).toMatch(/^#[0-9a-f]{6}$/));
      expect(new Set(c).size).toBe(10);
    }
  });
  it('gene palette follows the chosen colormap, same decile -> same colour regardless of mask', () => {
    const m = { expression: { source_layer: 'raw', quantization: 'detected-positive' } } as unknown as Manifest;
    const a = geneSpec(new Uint8Array([3, 3]), new Uint8Array([1, 1]), m, 'G', 'magma');
    expect(a.palette[3]).toBe(cmapColors('magma')[2]);
    expect(a.ramp?.colors).toEqual(cmapColors('magma'));
  });
  it('age spec has a ramp and a No-age entry', () => {
    const s = ageSpec([cell({ age_weeks: 5 }), cell({ age_weeks: 50 }), cell({ age_weeks: null })], new Uint8Array([1, 1, 1]), 'plasma');
    expect(s.ramp?.lo).toBe('5 w'); expect(s.legend[0].label).toBe('No age');
  });
});
