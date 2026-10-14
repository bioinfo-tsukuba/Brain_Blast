from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_2 = "#52514e"
GRID = "#e4e3df"
SERIES_1 = "#2a78d6"  # generation-best
SERIES_2 = "#eb6834"  # best-so-far


def _style(ax):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=TEXT_2, labelsize=9)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def plot_f1_by_generation(curve, path, model_name="", eval_name="prompt_opt_eval"):
    """F1 vs generation (gen-best and best-so-far), plus a recall / FPR companion figure."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    gens = curve["generation"].to_numpy()
    n_gen = max(20, int(gens.max()))

    fig, ax = plt.subplots(figsize=(8, 4.5), dpi=150, facecolor=SURFACE)
    _style(ax)
    ax.plot(gens, curve["best_so_far_f1"], color=SERIES_2, linewidth=2, drawstyle="steps-post",
            label="Best so far", zorder=2)
    ax.plot(gens, curve["generation_best_f1"], color=SERIES_1, linewidth=2, marker="o", markersize=6,
            markeredgecolor=SURFACE, markeredgewidth=1.5, label="Generation best", zorder=3)
    if 0 in gens:
        base = float(curve.loc[curve["generation"] == 0, "generation_best_f1"].iloc[0])
        ax.annotate(f"seed {base:.3f}", (0, base), xytext=(6, -14), textcoords="offset points",
                    fontsize=8, color=TEXT_2)
    last = curve.iloc[-1]
    ax.annotate(f"{last['best_so_far_f1']:.3f}", (last["generation"], last["best_so_far_f1"]),
                xytext=(6, 4), textcoords="offset points", fontsize=8, color=TEXT)
    ax.set_xlim(-0.5, n_gen + 0.8)
    ax.set_xticks(range(0, n_gen + 1, 2 if n_gen > 10 else 1))
    ax.set_ylim(0, 1)
    ax.set_xlabel("Generation", color=TEXT, fontsize=10)
    ax.set_ylabel("F1", color=TEXT, fontsize=10)
    title = f"Prompt optimization: F1 on {eval_name}"
    ax.set_title(title + (f"\n{model_name}" if model_name else ""), color=TEXT, fontsize=11, loc="left")
    leg = ax.legend(frameon=False, loc="lower right", fontsize=9)
    for t in leg.get_texts():
        t.set_color(TEXT)
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE)
    plt.close(fig)

    # Companion: recall and FPR of the generation-best prompt, as two panels (no dual axis).
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), dpi=150, facecolor=SURFACE, sharex=True)
    for ax, col, label in [(axes[0], "recall", "Recall"), (axes[1], "FPR", "FPR")]:
        _style(ax)
        ax.plot(gens, curve[col], color=SERIES_1, linewidth=2, marker="o", markersize=5,
                markeredgecolor=SURFACE, markeredgewidth=1.2)
        ax.set_ylim(0, 1)
        ax.set_xlim(-0.5, n_gen + 0.5)
        ax.set_xlabel("Generation", color=TEXT, fontsize=10)
        ax.set_title(f"{label} (generation best)", color=TEXT, fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(path.with_name(path.stem.replace("f1", "recall_fpr") + path.suffix), facecolor=SURFACE)
    plt.close(fig)
