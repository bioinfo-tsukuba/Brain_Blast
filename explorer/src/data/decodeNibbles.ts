import { MISSING } from './schema';

/** Gene stride in bytes: two cell codes per byte (even cell -> low nibble, odd -> high nibble). */
export const geneStride = (nCells: number) => Math.ceil(nCells / 2);

export function decodeGene(chunk: Uint8Array, geneIndex: number, nCells: number): Uint8Array {
  const st = geneStride(nCells);
  const start = geneIndex * st;
  if (start + st > chunk.length) throw new Error(`chunk too small: need ${start + st} bytes, have ${chunk.length}`);
  const out = new Uint8Array(nCells);
  for (let i = 0; i < nCells; i++) {
    const b = chunk[start + (i >> 1)];
    out[i] = i & 1 ? b >> 4 : b & 0x0f;
  }
  return out;
}

export function packGene(codes: ArrayLike<number>): Uint8Array {
  const n = codes.length;
  const out = new Uint8Array(geneStride(n));
  for (let i = 0; i < n; i++) {
    const c = codes[i];
    if (c > 10 && c !== MISSING) throw new Error(`reserved code ${c}`);
    out[i >> 1] |= i & 1 ? c << 4 : c;
  }
  if (n & 1) out[out.length - 1] |= MISSING << 4;
  return out;
}

/** Small LRU cache for in-memory chunk buffers. */
export class LruCache<V> {
  private m = new Map<string, V>();
  constructor(private cap: number) {}
  get(k: string): V | undefined {
    const v = this.m.get(k);
    if (v !== undefined) { this.m.delete(k); this.m.set(k, v); }
    return v;
  }
  set(k: string, v: V) {
    this.m.delete(k); this.m.set(k, v);
    while (this.m.size > this.cap) this.m.delete(this.m.keys().next().value as string);
  }
  get size() { return this.m.size; }
}
