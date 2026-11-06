import { useEffect, useRef, useState } from 'react';
import createScatterplot from 'regl-scatterplot';
import type { ColorSpec } from '../data/colors';

export interface ViewSync {
  /** shared camera between plots; each plot registers a setter */
  listeners: Set<(v: Float32Array | number[], src: unknown) => void>;
}
export const newViewSync = (): ViewSync => ({ listeners: new Set() });

interface Props {
  coords: Float32Array; // normalised [-1,1] xy interleaved
  spec: ColorSpec;
  mask: Uint8Array;
  selected: number[];
  onHover: (i: number | null, cx: number, cy: number) => void;
  onSelect: (idx: number[]) => void;
  sync?: ViewSync;
  resetSignal: number;
  label?: string;
  forceFail?: boolean;
}

// Dot size depends on how much of the window the UMAP occupies (cameraView[0] = 1 means the
// [-1,1] embedding exactly fits the window). Zoomed far out (UMAP small) -> bigger dots,
// ~fit -> medium, zoomed in -> gradually smaller. The library's own zoom scaling is disabled ('constant').
const FIT_POINT_SIZE = 3.5;
const MIN_POINT_SIZE = 1.5;
const MAX_POINT_SIZE = 8;
const sizeForView = (v: ArrayLike<number>) =>
  Math.min(MAX_POINT_SIZE, Math.max(MIN_POINT_SIZE, FIT_POINT_SIZE * Math.pow(Math.max(v[0], 1e-3), -0.5)));

export function webglAvailable(): boolean {
  try {
    const c = document.createElement('canvas');
    return !!(c.getContext('webgl2') || c.getContext('webgl'));
  } catch { return false; }
}

export default function UmapPlot(p: Props) {
  const wrap = useRef<HTMLDivElement>(null);
  const canvas = useRef<HTMLCanvasElement>(null);
  const sp = useRef<any>(null);
  const props = useRef(p);
  props.current = p;
  const [err, setErr] = useState<string | null>(null);
  const applying = useRef(false);

  useEffect(() => {
    if (!webglAvailable()) { setErr('WebGL is not available in this browser, so the UMAP cannot be drawn.'); return; }
    const el = wrap.current!;
    let plot: any;
    try {
      plot = createScatterplot({
        canvas: canvas.current!, width: el.clientWidth, height: el.clientHeight, pointSize: FIT_POINT_SIZE, pointScaleMode: 'constant',
        colorBy: 'valueA', opacityBy: 'valueB', opacity: [0, 0.9], pointColor: ['#888', '#000'], pointColorActive: '#000000', pointColorHover: '#000000',
        backgroundColor: '#ffffff', lassoColor: [0.1, 0.4, 0.9, 1], xScale: undefined, yScale: undefined,
      } as any);
    } catch (e) { setErr(`Could not initialise WebGL renderer: ${(e as Error).message}`); return; }
    sp.current = plot;
    plot.subscribe('pointOver', (i: number) => {
      const r = canvas.current!.getBoundingClientRect();
      lastMouse.current = lastMouse.current ?? [r.left, r.top];
      if (props.current.mask[i]) props.current.onHover(i, lastMouse.current[0], lastMouse.current[1]);
    });
    plot.subscribe('pointOut', () => props.current.onHover(null, 0, 0));
    plot.subscribe('select', ({ points }: { points: number[] }) => {
      if (applying.current) return;
      props.current.onSelect(points.filter((i) => props.current.mask[i]));
    });
    plot.subscribe('deselect', () => { if (!applying.current) props.current.onSelect([]); });
    plot.subscribe('view', ({ cameraView }: { cameraView: number[] }) => {
      plot.set({ pointSize: sizeForView(cameraView) }, { preventEvent: true } as any);
      if (applying.current) return;
      props.current.sync?.listeners.forEach((fn) => fn(cameraView, plot));
    });
    const ro = new ResizeObserver(() => plot.set({ width: el.clientWidth, height: el.clientHeight }));
    ro.observe(el);
    const move = (e: MouseEvent) => { lastMouse.current = [e.clientX, e.clientY]; };
    el.addEventListener('mousemove', move);
    return () => { ro.disconnect(); el.removeEventListener('mousemove', move); plot.destroy(); sp.current = null; };
  }, []);
  const lastMouse = useRef<[number, number] | null>(null);

  // (re)register the shared-camera listener whenever the sync group changes (Link zoom/pan toggle)
  useEffect(() => {
    const sync = p.sync;
    if (!sync) return;
    const setter = (v: Float32Array | number[], src: unknown) => {
      const plot = sp.current;
      if (!plot || src === plot) return;
      applying.current = true;
      plot.set({ cameraView: v, pointSize: sizeForView(v) }, { preventEvent: true } as any);
      applying.current = false;
    };
    sync.listeners.add(setter);
    return () => { sync.listeners.delete(setter); };
  }, [p.sync]);

  // data / colours
  // regl-scatterplot rejects draw() while a previous draw is in flight, which would silently drop
  // the update (new palette, stale per-point values). Serialise: always (re)draw the latest props.
  const drawing = useRef(false);
  const dirty = useRef(false);
  const redraw = useRef<() => void>(() => {});
  redraw.current = () => {
    const plot = sp.current;
    if (!plot) return;
    if (drawing.current) { dirty.current = true; return; }
    const q = props.current;
    const n = q.coords.length / 2;
    const x = new Float32Array(n), y = new Float32Array(n), a = new Float32Array(n), v = new Float32Array(n);
    for (let i = 0; i < n; i++) { x[i] = q.coords[2 * i]; y[i] = q.coords[2 * i + 1]; a[i] = q.spec.idx[i]; v[i] = q.mask[i]; }
    drawing.current = true; dirty.current = false;
    applying.current = true;
    plot.set({ pointColor: q.spec.palette as any, colorBy: 'valueA', opacityBy: 'valueB', opacity: [0, 0.9] } as any);
    const done = () => {
      drawing.current = false;
      if (dirty.current) { redraw.current(); return; }
      applying.current = false;
      if (sp.current !== plot) return; // destroyed while drawing
      const c = props.current;
      plot.select(c.selected.filter((i) => c.mask[i]), { preventEvent: true });
    };
    plot.draw({ x, y, valueA: a, valueB: v } as any).then(done, done);
  };
  useEffect(() => { redraw.current(); }, [p.coords, p.spec, p.mask]);

  useEffect(() => {
    const plot = sp.current;
    if (!plot) return;
    applying.current = true;
    if (p.selected.length) plot.select(p.selected.filter((i) => p.mask[i]), { preventEvent: true });
    else plot.deselect({ preventEvent: true });
    applying.current = false;
  }, [p.selected]);

  useEffect(() => { sp.current?.reset(); }, [p.resetSignal]);

  return (
    <div className="plot-wrap" ref={wrap} aria-label={p.label ?? 'UMAP scatterplot'}>
      {p.label && <div className="plot-label">{p.label}</div>}
      <canvas ref={canvas} />
      {err && <div className="plot-error" role="alert">{err}</div>}
    </div>
  );
}
