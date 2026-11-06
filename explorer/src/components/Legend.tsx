import type { ColorSpec } from '../data/colors';

const MAX_ROWS = 8;
/** Compact legend, overlaid at the bottom-right of a UMAP window. */
export default function Legend({ spec }: { spec: ColorSpec }) {
  const rows = spec.legend.slice(0, MAX_ROWS);
  return (
    <div className="legend" title={spec.note}>
      <div className="legend-title">{spec.title}</div>
      {spec.ramp && (
        <div className="ramp-wrap">
          <div className="ramp">{spec.ramp.colors.map((c, i) => <span key={i} style={{ background: c }} />)}</div>
          <div className="ramp-labels"><span>{spec.ramp.lo}</span><span>{spec.ramp.hi}</span></div>
        </div>
      )}
      <ul>
        {rows.map((l) => (
          <li key={l.label}><span className="sw" style={{ background: l.color }} />{l.label}{l.count != null && <em> {l.count.toLocaleString()}</em>}</li>
        ))}
        {spec.legend.length > MAX_ROWS && <li className="more">+{spec.legend.length - MAX_ROWS} more</li>}
      </ul>
    </div>
  );
}
