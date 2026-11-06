import type { Cell, Dataset, Gene, Manifest } from './schema';
import { decodeGene, LruCache } from './decodeNibbles';

const BASE = import.meta.env.BASE_URL;
export const resolveUrl = (...parts: string[]) => BASE + parts.join('/');

async function getJson<T>(url: string, signal?: AbortSignal): Promise<T> {
  const r = await fetch(url, { signal });
  if (!r.ok) throw new Error(`${url}: HTTP ${r.status}`);
  try { return (await r.json()) as T; } catch { throw new Error(`${url}: not valid JSON (corrupt file?)`); }
}

export function validateManifest(m: Manifest) {
  if (m.schema_version !== 1) throw new Error(`Unsupported schema_version ${m.schema_version}`);
  if (m.expression.dtype !== 'packed_uint4') throw new Error('Unsupported expression dtype');
}

/** Load real data from `data/` if present; otherwise the synthetic demo in `demo/`. */
export async function loadDataset(signal?: AbortSignal): Promise<Dataset> {
  let dir = 'data';
  let manifest: Manifest | null = null;
  try {
    const r = await fetch(resolveUrl(dir, 'manifest.json'), { signal });
    if (r.ok && (r.headers.get('content-type') ?? '').includes('json')) manifest = (await r.json()) as Manifest;
  } catch (e) { if ((e as Error).name === 'AbortError') throw e; }
  if (!manifest) { dir = 'demo'; manifest = await getJson<Manifest>(resolveUrl(dir, 'manifest.json'), signal); }
  validateManifest(manifest);
  const [cells, genes, embBuf] = await Promise.all([
    getJson<Cell[]>(resolveUrl(dir, manifest.cells_file), signal),
    getJson<Gene[]>(resolveUrl(dir, manifest.genes_file), signal),
    fetch(resolveUrl(dir, manifest.embedding.file), { signal }).then((r) => {
      if (!r.ok) throw new Error(`embedding: HTTP ${r.status}`);
      return r.arrayBuffer();
    }),
  ]);
  const n = manifest.n_cells;
  if (cells.length !== n) throw new Error(`cells.json has ${cells.length} rows, manifest says ${n}`);
  if (genes.length !== manifest.n_genes) throw new Error('genes.json length mismatch');
  if (embBuf.byteLength !== n * 8) throw new Error('embedding.bin size mismatch');
  return { baseUrl: resolveUrl(dir) + '/', manifest, cells, genes, xy: new Float32Array(embBuf) };
}

const chunkCache = new LruCache<Uint8Array>(64);

/** Fetch (cached) chunk and decode one gene to per-cell codes. Throws AbortError on abort. */
export async function loadGeneCodes(ds: Dataset, gene: Gene, signal?: AbortSignal): Promise<Uint8Array> {
  const key = ds.baseUrl + gene.chunk;
  let chunk = chunkCache.get(key);
  if (!chunk) {
    const r = await fetch(ds.baseUrl + gene.chunk, { signal });
    if (!r.ok) throw new Error(`${gene.chunk}: HTTP ${r.status}`);
    chunk = new Uint8Array(await r.arrayBuffer());
    chunkCache.set(key, chunk);
  }
  return decodeGene(chunk, gene.index, ds.manifest.n_cells);
}
