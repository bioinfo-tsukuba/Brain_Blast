import { useEffect, useState } from 'react';
import type { Dataset } from '../data/schema';
import { loadDataset } from '../data/fetchData';
import Explore from '../pages/Explore';
import Downloads from '../pages/Downloads';

const useHashRoute = () => {
  const [h, setH] = useState(window.location.hash || '#/');
  useEffect(() => {
    const f = () => setH(window.location.hash || '#/');
    window.addEventListener('hashchange', f);
    return () => window.removeEventListener('hashchange', f);
  }, []);
  return h;
};

export default function App() {
  const route = useHashRoute();
  const [ds, setDs] = useState<Dataset | null>(null);
  const [err, setErr] = useState<string | null>(null);
  useEffect(() => {
    const ac = new AbortController();
    loadDataset(ac.signal).then(setDs).catch((e: Error) => { if (e.name !== 'AbortError') setErr(e.message); });
    return () => ac.abort();
  }, []);
  const downloads = route.startsWith('#/downloads');
  const m = ds?.manifest;
  return (
    <div className="app">
      <header>
        <div>
          <h1>{m?.title ?? 'Kanade UMAP Explorer'}</h1>
          <div className="sub">{m ? `Mouse microglia | ${Object.keys(m.condition_counts).join(' vs ')} | ${m.n_cells.toLocaleString()} cells | ${m.n_genes.toLocaleString()} genes` : 'Loading…'}</div>
        </div>
        <nav>
          <a href="#/" className={!downloads ? 'on' : ''}>Explore</a>
          <a href="#/downloads" className={downloads ? 'on' : ''}>Data &amp; Downloads</a>
        </nav>
      </header>
      {m?.is_demo && <div className="demo-banner" role="alert">DEMO DATA — labels, expression and UMAP are partly shuffled/noised; not for biological interpretation.</div>}
      {err && <div className="error" role="alert">Failed to load data: {err}. Check that <code>public/data</code> or <code>public/demo</code> exists (see README).</div>}
      {!ds && !err && !downloads && <div className="loading" role="status">Loading dataset…</div>}
      {downloads ? <Downloads ds={ds} /> : ds && <Explore ds={ds} />}
    </div>
  );
}
