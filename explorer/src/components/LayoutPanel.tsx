import { useState } from 'react';

export interface LayoutItem { id: number; label: string }

/** Grid template shared by the main window grid and this miniature, so both always have the same shape. */
export function gridTemplate(n: number): { columns: string; rows: string } {
  const cols = n <= 1 ? 1 : n === 2 || n === 4 ? 2 : 3;
  const rows = Math.ceil(n / cols);
  return { columns: `repeat(${cols}, minmax(0, 1fr))`, rows: `repeat(${rows}, minmax(0, 1fr))` };
}

interface Props { items: LayoutItem[]; onSwap: (a: number, b: number) => void }

/** Miniature of the window grid; drag a tile onto another to swap their positions (click, then click another, also works). */
export default function LayoutPanel({ items, onSwap }: Props) {
  const [drag, setDrag] = useState<number | null>(null);
  const [over, setOver] = useState<number | null>(null);
  const [picked, setPicked] = useState<number | null>(null);
  const t = gridTemplate(items.length);
  const done = () => { setDrag(null); setOver(null); };
  return (
    <div className="layoutpanel">
      <h2>Layout</h2>
      <div className="mini-grid" style={{ gridTemplateColumns: t.columns, gridTemplateRows: t.rows }}>
        {items.map((it, k) => (
          <button
            key={it.id}
            draggable
            className={`mini-tile${drag === it.id ? ' dragging' : ''}${over === it.id && drag !== it.id ? ' over' : ''}${picked === it.id ? ' picked' : ''}`}
            onDragStart={(e) => { setDrag(it.id); e.dataTransfer.effectAllowed = 'move'; e.dataTransfer.setData('text/plain', String(it.id)); }}
            onDragOver={(e) => { e.preventDefault(); e.dataTransfer.dropEffect = 'move'; if (over !== it.id) setOver(it.id); }}
            onDragLeave={() => setOver((o) => (o === it.id ? null : o))}
            onDrop={(e) => { e.preventDefault(); if (drag != null && drag !== it.id) onSwap(drag, it.id); done(); }}
            onDragEnd={done}
            onClick={() => {
              if (picked == null) setPicked(it.id);
              else { if (picked !== it.id) onSwap(picked, it.id); setPicked(null); }
            }}
            title="Drag onto another tile to swap (or click two tiles)"
            aria-label={`Window ${k + 1}: ${it.label}. Drag or click to swap with another window.`}
          >
            <span className="mini-n">{k + 1}</span>
            <span className="mini-l">{it.label}</span>
          </button>
        ))}
      </div>
      <p className="note">Drag a tile onto another to swap.</p>
    </div>
  );
}
