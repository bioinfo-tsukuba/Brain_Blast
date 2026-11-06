import type { Cell } from '../data/schema';

export default function CellInspector({ cell, visible, extra = [] }: { cell: Cell; visible: boolean; extra?: [string, string][] }) {
  return (
    <div className="inspector">
      <h3>Cell inspector</h3>
      {!visible && <p className="warn">This cell is excluded by the current filters (still pinned).</p>}
      <table>
        <tbody>
          {Object.entries(cell).map(([k, v]) => (
            <tr key={k}><th>{k}</th><td>{v == null ? <i>Unknown</i> : String(v)}</td></tr>
          ))}
          {extra.map(([k, v]) => <tr key={k}><th>{k}</th><td>{v}</td></tr>)}
        </tbody>
      </table>
    </div>
  );
}
