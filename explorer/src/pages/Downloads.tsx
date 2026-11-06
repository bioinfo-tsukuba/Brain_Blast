import type { Dataset } from '../data/schema';

export default function Downloads({ ds }: { ds: Dataset | null }) {
  return (
    <div className="page">
      <h1>Data &amp; Downloads</h1>
      <p className="tbd">TBD — Data downloads are not available yet.</p>
      <p>Source data, downloadable files, the metadata schema, publication / citation and license information will be added after release decisions have been made.
        Browsing the visualization is not an approved data release.</p>
      {ds && (
        <>
          <h2>Currently loaded visualization (informational)</h2>
          <ul>
            <li>{ds.manifest.is_demo ? 'DEMO — perturbed (shuffled + noised); not measured data' : 'Real data (not released)'}</li>
            <li>{ds.manifest.n_cells.toLocaleString()} cells, {ds.manifest.n_genes.toLocaleString()} genes</li>
            <li>Expression coloring: {ds.manifest.expression.source_layer}, {ds.manifest.expression.quantization}</li>
          </ul>
        </>
      )}
    </div>
  );
}
