"""Paper figures from results/tables. Output: results/figures/*.png + .pdf

  Fig 2  AUPRC lift per method x cytokine, one panel per condition   (RQ2)
  Fig 3  Specificity: cytokine ranking x gold-standard set           (RQ2)
  Fig 4  Donor-half and guide replication                            (RQ2)
  Fig 5  Robust non-canonical regulators x cytokine x condition      (RQ3)
  Fig 6  Recovery vs activation state, lift and AUPRC                (RQ3)
  Fig 7  Signature collinearity and recovery after ISG removal       (RQ2)

Fig 1 (study schematic): python 05_figures.py --fig1
"""
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

import config as C
from cytomap import viz
from cytomap import load_gold
from cytomap.core import cyt_key

T, F, S = C.RES / "tables", C.RES / "figures", C.RES / "scores"
LIVE_LIFT = C.LIVE_LIFT  # the day-5 gate; single source of truth in config.py


def conditions_present(values) -> list:
    """Conditions in biological order (Rest -> 8h -> 48h), not alphabetical."""
    seen = set(values)
    return [c for c in C.CONDITIONS if c in seen]


# ---------------------------------------------------------------------------
# Fig 2: recovery of the gold standard, by method
# ---------------------------------------------------------------------------
def fig2_benchmark() -> None:
    p = T / "recovery.csv"
    if not p.exists():
        print("  skipping Fig 2: results/tables/recovery.csv not found")
        return
    rec = pd.read_csv(p)
    if rec.empty or "AUPRC" not in rec.columns:
        print("  skipping Fig 2: recovery.csv has no scored axes "
              "(expected under Fallback A, whose axes are not cytokines)")
        return
    b = rec[rec.direction == "block"].assign(lift=lambda d: d.AUPRC / d.baseline_AUPRC)
    conds = conditions_present(b.condition)
    methods = [m for m in viz.SERIES if m in set(b.method)]
    if b.empty or not conds or not methods:
        print("  skipping Fig 2: no suppressor-direction rows to plot")
        return
    # Axes with fewer than MIN_GOLD usable suppressors are reported but excluded from
    # headline claims (notes/prespecified_rules.md). They MUST be visually marked: their
    # bars are the tallest in the figure precisely because a tiny gold set makes the
    # random baseline tiny, so an unmarked bar invites exactly the wrong reading.
    under = (b.groupby("cytokine")["underpowered"].any().to_dict()
             if "underpowered" in b.columns else {})
    n_gold = (b.groupby("cytokine")["n_gold_usable_any_condition"].max().to_dict()
              if "n_gold_usable_any_condition" in b.columns
              else b.groupby("cytokine")["n_gold_in_screen"].max().to_dict())
    order = (b[b.method == methods[0]].groupby("cytokine")["lift"]
             .median().sort_values(ascending=False).index.tolist())

    fig, axes = plt.subplots(1, len(conds), figsize=(3.05 * len(conds), 3.1),
                             sharey=True, constrained_layout=True)
    axes = np.atleast_1d(axes)
    width = 0.8 / len(methods)
    for ax, cond in zip(axes, conds):
        sub = b[b.condition == cond].set_index(["method", "cytokine"])["lift"]
        x = np.arange(len(order))
        for i, m in enumerate(methods):
            vals = [sub.get((m, c), np.nan) for c in order]
            ax.bar(x + i * width - 0.4 + width / 2, vals, width * 0.88,
                   color=viz.SERIES[m], label=m, linewidth=0)
        ax.axhline(LIVE_LIFT, color=viz.TEXT_SECONDARY, lw=0.7, ls=(0, (3, 2)))
        labels = [f"{c}*" if under.get(c) else c for c in order]
        ax.set_xticks(x, labels, rotation=90)
        ax.tick_params(axis="x", labelsize=6)
        for lab, c in zip(ax.get_xticklabels(), order):
            if under.get(c):
                lab.set_color(viz.TEXT_SECONDARY)
                lab.set_style("italic")
        ax.set_yscale("log")  # lift spans ~1x to several hundred x
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}x"))
        ax.yaxis.set_minor_formatter(mticker.NullFormatter())
        ax.set_title(cond)
        ax.grid(axis="y", alpha=0.7)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("AUPRC lift over random")
    axes[-1].annotate(f"live-axis gate ({LIVE_LIFT:g}x)",
                      xy=(1.02, LIVE_LIFT), xycoords=("axes fraction", "data"),
                      va="center", fontsize=6, color=viz.TEXT_SECONDARY,
                      annotation_clip=False)
    if any(under.values()):
        marked = ", ".join(f"{c} (n={n_gold.get(c, 0):.0f})"
                           for c in order if under.get(c))
        # supxlabel, not annotate: constrained_layout reserves space for it properly,
        # whereas an unclipped annotation below the axes distorts the whole grid.
        fig.supxlabel(
            f"* fewer than {C.MIN_GOLD} usable suppressors, so the random baseline is "
            f"tiny and the lift is not comparable across axes: {marked}",
            fontsize=5.5, color=viz.TEXT_SECONDARY, x=0.01, ha="left")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper left", ncol=len(methods))
    fig.suptitle("Recovery of known suppressors, by mining method",
                 fontsize=9, x=0.98, ha="right")
    viz.save(fig, F / "fig2_benchmark.png")


# ---------------------------------------------------------------------------
# Fig 3: specificity
# ---------------------------------------------------------------------------
def fig3_specificity() -> None:
    paths = [T / f"specificity_{c}.csv" for c in C.CONDITIONS]
    paths = [p for p in paths if p.exists()]
    if not paths:
        print("  skipping Fig 3: no specificity tables found")
        return
    mats = [pd.read_csv(p, index_col=0) for p in paths]
    keep = [(q, m) for q, m in zip(paths, mats) if m.shape[0] and m.shape[1]]
    if not keep:
        print("  skipping Fig 3: specificity tables are empty "
              "(no cytokine axis overlaps a gold set)")
        return
    paths, mats = [k[0] for k in keep], [k[1] for k in keep]

    fig, axes = plt.subplots(1, len(mats), figsize=(2.9 * len(mats), 3.0),
                             constrained_layout=True)
    axes = np.atleast_1d(axes)
    im = None
    for ax, p, mat in zip(axes, paths, mats):
        # Values are median percentile ranks: LOW = the gold set sits at the top
        # of that ranking. Reversed ramp so dark = specific.
        im = ax.imshow(mat.to_numpy(dtype=float), cmap=viz.SEQUENTIAL.reversed(),
                       vmin=0, vmax=1)
        ax.set_xticks(range(mat.shape[1]), mat.columns, rotation=90)
        ax.set_yticks(range(mat.shape[0]), mat.index)
        ax.set_title(p.stem.replace("specificity_", ""))
        ax.set_xlabel("gold-standard suppressor set")
        viz.bare(ax)
    axes[0].set_ylabel("cytokine ranking")
    cb = fig.colorbar(im, ax=axes, shrink=0.7, pad=0.02)
    cb.set_label("median percentile rank (lower = more specific)")
    cb.outline.set_visible(False)
    fig.suptitle("Specificity: a dark diagonal means the method reads the right cytokine",
                 fontsize=9, y=1.06)
    viz.save(fig, F / "fig3_specificity.png")


# ---------------------------------------------------------------------------
# Fig 4: replication
# ---------------------------------------------------------------------------
def _read_scores(tag: str, cond: str, method: str) -> pd.DataFrame | None:
    f = S / f"{tag}_{cond}_{method}.csv.gz"
    if not f.exists():
        return None
    return pd.read_csv(f, index_col=0).groupby(level=0).mean()


def fig4_replication() -> None:
    p = T / "replication.csv"
    if not p.exists():
        print("  skipping Fig 4: results/tables/replication.csv not found")
        return
    rep = pd.read_csv(p)
    rep = rep[rep.method == "connectivity"]
    if rep.empty:
        print("  skipping Fig 4: no connectivity replication rows")
        return

    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.7), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1.05, 1]})

    # Left: the scatter the Spearman is measuring, for the best-replicating axis
    ax = axes[0]
    donor = rep[rep.split.str.startswith("donors")]
    pool = donor if len(donor) else rep
    # Showcase a BENCHMARKED axis. The global best is whichever of the 87 dictionary
    # cytokines happens to replicate best (Noggin, as it turns out) -- a fine number,
    # but not an axis any claim in this report rests on.
    gold_axes = {cyt_key(c) for c in load_gold(C.GOLD)[0]}
    on_gold = pool[pool.cytokine.map(cyt_key).isin(gold_axes)]
    best = (on_gold if len(on_gold) else pool).nlargest(1, "spearman")
    drawn = False
    if len(best):
        row = best.iloc[0]
        a_tag, b_tag = str(row.split).split(" vs ")
        a, b = _read_scores(a_tag, row.condition, "connectivity"), _read_scores(b_tag, row.condition, "connectivity")
        if a is not None and b is not None and row.cytokine in a.columns:
            j = pd.concat([a[row.cytokine].rename("a"), b[row.cytokine].rename("b")],
                          axis=1).dropna()
            ax.scatter(j["a"], j["b"], s=5, color=viz.SERIES["connectivity"],
                       alpha=0.55, linewidths=0.4, edgecolors=viz.SURFACE)
            lim = float(np.nanmax(np.abs(j.to_numpy()))) * 1.05
            ax.plot([-lim, lim], [-lim, lim], color=viz.TEXT_SECONDARY, lw=0.7, ls=(0, (3, 2)))
            ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
            ax.set_xlabel(f"connectivity score, {a_tag}")
            ax.set_ylabel(f"connectivity score, {b_tag}")
            ax.set_title(f"{row.cytokine}, {row.condition} (rho = {row.spearman:.2f})")
            ax.grid(alpha=0.7); ax.set_axisbelow(True)
            drawn = True
    if not drawn:
        ax.text(0.5, 0.5, "per-knockdown scores not on disk", ha="center", va="center",
                transform=ax.transAxes, fontsize=7, color=viz.TEXT_SECONDARY)
        viz.bare(ax); ax.set_xticks([]); ax.set_yticks([])

    # Right: Spearman per cytokine, every split
    ax = axes[1]
    order = rep.groupby("cytokine")["spearman"].median().sort_values().index.tolist()
    palette = list(viz.SERIES.values())
    for i, (split, g) in enumerate(rep.groupby("split")):
        med = g.groupby("cytokine")["spearman"].median().reindex(order)
        ax.scatter(med.to_numpy(), range(len(order)), s=22, color=palette[i % len(palette)],
                   label=split, linewidths=0.6, edgecolors=viz.SURFACE, zorder=3)
    # 87 cytokine names on one axis is an unreadable smear. Name only the benchmarked
    # axes; the rest stay as points, which is all they are being used for here. Even
    # then, two gold axes adjacent in rank sit ~2.4 pt apart and overlap at any legible
    # size, so the labels are spread to a minimum gap and leader lines put each back on
    # its own row. Marked gold axes also get a filled marker, so identity is not
    # carried by the label alone.
    gold_axes = {cyt_key(c) for c in load_gold(C.GOLD)[0]}
    marked = [(i, c) for i, c in enumerate(order) if cyt_key(c) in gold_axes]
    ax.set_yticks([])
    med_all = rep.groupby("cytokine")["spearman"].median().reindex(order)
    ax.scatter([med_all.iloc[i] for i, _ in marked], [i for i, _ in marked], s=26,
               facecolor=viz.SERIES["connectivity"], edgecolors=viz.TEXT_PRIMARY,
               linewidths=0.7, zorder=4)
    gap = len(order) / 26.0           # minimum rows between two label baselines
    ys, lo = [], -1e9
    for i, _ in marked:               # single upward pass: order is already ascending
        y = max(float(i), lo + gap)
        ys.append(y); lo = y
    shift = max(0.0, ys[-1] - (len(order) - 1)) if ys else 0.0
    ys = [y - shift for y in ys]      # keep the block inside the axis
    # Both ends in the y-axis transform: x in axes fraction, y in data rows, so the
    # leader is drawn in one coordinate system and no unit conversion is needed.
    tr = ax.get_yaxis_transform()
    for (i, c), y in zip(marked, ys):
        straight = abs(y - i) < 0.4
        ax.annotate(c, xy=(0.0, i), xytext=(-0.012 if straight else -0.05, y),
                    xycoords=tr, textcoords=tr, ha="right", va="center",
                    fontsize=5.5, color=viz.TEXT_PRIMARY, annotation_clip=False,
                    arrowprops=None if straight else
                    dict(arrowstyle="-", lw=0.4, color=viz.TEXT_SECONDARY,
                         shrinkA=2, shrinkB=1))
    ax.set_ylim(-1.5, len(order) + 0.5)
    ax.set_xlabel("Spearman between independent halves")
    ax.axvline(0, color=viz.GRID, lw=0.6)
    ax.grid(axis="x", alpha=0.7); ax.set_axisbelow(True)
    ax.set_title("Replication by cytokine")
    if rep.split.nunique() > 1:
        ax.legend(loc="lower right")
    viz.save(fig, F / "fig4_replication.png")


# ---------------------------------------------------------------------------
# Fig 5: robust non-canonical regulators
# ---------------------------------------------------------------------------
def fig5_regulators(top_n: int = 25) -> None:
    p = T / "regulators_noncanonical.csv"
    if not p.exists():
        print("  skipping Fig 5: results/tables/regulators_noncanonical.csv not found")
        return
    regs = pd.read_csv(p)
    if regs.empty:
        print("  skipping Fig 5: no non-canonical regulators called")
        return

    keep = (regs.assign(a=regs.score.abs()).groupby("knockdown")["a"]
            .max().nlargest(top_n).index.tolist())
    sub = regs[regs.knockdown.isin(keep)]
    conds = conditions_present(sub.condition)
    cytokines = sorted(sub.cytokine.unique())
    vmax = float(sub.score.abs().max())

    fig, axes = plt.subplots(1, len(conds),
                             figsize=(2.4 * len(conds) + 0.8, 0.18 * len(keep) + 1.7),
                             sharey=True, constrained_layout=True)
    axes = np.atleast_1d(axes)
    cmap = viz.DIVERGING.copy()
    cmap.set_bad(viz.SURFACE)  # not called is not the same as a score of zero
    im = None
    for ax, cond in zip(axes, conds):
        mat = (sub[sub.condition == cond]
               .pivot_table(index="knockdown", columns="cytokine", values="score", aggfunc="mean")
               .reindex(index=keep, columns=cytokines))
        im = ax.imshow(mat.to_numpy(dtype=float), cmap=cmap,
                       norm=viz.signed_norm(vmax), aspect="auto")
        ax.set_xticks(range(len(cytokines)), cytokines, rotation=90)
        ax.set_title(cond)
        viz.bare(ax)
    axes[0].set_yticks(range(len(keep)), keep)
    cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.02)
    cb.set_label("connectivity score (negative = suppresses)\nblank = not called in that condition")
    cb.outline.set_visible(False)
    fig.suptitle("Robust non-canonical regulators of cytokine responsiveness", fontsize=9)
    viz.save(fig, F / "fig5_regulators.png")


# ---------------------------------------------------------------------------
# Fig 6: how recovery moves with activation state
# ---------------------------------------------------------------------------
FAMILY_COLOR = {"gamma-chain": viz.SERIES["connectivity"],
                "interferon": viz.SERIES["correlation"],
                "other": viz.TEXT_SECONDARY}


def fig6_context() -> None:
    """Both panels, because lift alone misleads: a lift of 3132 can be one gold gene
    at rank 2. AUPRC on the right gives the absolute scale the lift ratio hides."""
    p = T / "followup_context.csv"
    if not p.exists():
        print("  skipping Fig 6: results/tables/followup_context.csv not found "
              "(run 08_followups.py)")
        return
    d = pd.read_csv(p)
    if d.empty:
        print("  skipping Fig 6: no powered axes with all three conditions")
        return
    conds = [c for c in C.CONDITIONS]
    x = np.arange(len(conds))
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.2), constrained_layout=True)

    for ax, (stem, lab, logy) in zip(axes, [("lift_", "AUPRC lift over random", True),
                                            ("AUPRC_", "AUPRC", True)]):
        ends = []
        for _, r in d.iterrows():
            y = np.array([r[f"{stem}{c}"] for c in conds], dtype=float)
            col = FAMILY_COLOR.get(r.family, viz.TEXT_SECONDARY)
            lw = 1.6 if r.family != "other" else 0.9
            ax.plot(x, y, color=col, lw=lw, marker="o", ms=3.4,
                    alpha=1.0 if r.family != "other" else 0.55, zorder=3,
                    markeredgecolor=viz.SURFACE, markeredgewidth=0.5)
            ends.append((float(y[-1]), r.cytokine, col))
        if logy:
            ax.set_yscale("log")
        # Direct labels at the line ends, pushed apart in log space. IL-2 and IL-15 end
        # within 7% of each other on the AUPRC panel and overprint without this.
        ends.sort()
        lo, span = -1e9, np.log10(max(e[0] for e in ends) / min(e[0] for e in ends))
        gap = span * 0.045
        for val, name, col in ends:
            yl = max(np.log10(val), lo + gap)
            lo = yl
            ax.annotate(f" {name}", xy=(x[-1], val), xytext=(x[-1] + 0.06, 10 ** yl),
                        fontsize=5.5, va="center", ha="left", color=col,
                        annotation_clip=False,
                        arrowprops=None if abs(yl - np.log10(val)) < gap * 0.3 else
                        dict(arrowstyle="-", lw=0.4, color=col, shrinkA=1, shrinkB=1))
        ax.set_xticks(x, conds)
        ax.set_xlim(-0.15, len(conds) - 1 + 0.75)
        ax.set_ylabel(lab)
        ax.grid(axis="y", alpha=0.7)
        ax.set_axisbelow(True)
        viz.bare(ax)
    axes[0].axhline(C.LIVE_LIFT, color=viz.TEXT_SECONDARY, lw=0.6, ls=(0, (3, 2)))
    axes[0].annotate(f"{C.LIVE_LIFT:g}x gate", xy=(1.0, C.LIVE_LIFT), fontsize=5,
                     va="bottom", ha="center", color=viz.TEXT_SECONDARY)
    fig.suptitle("Recovery of known suppressors shifts with activation state "
                 "(powered axes only)", fontsize=8.5)
    fig.supxlabel("blue, common gamma-chain (IL-2, IL-7, IL-15)   |   "
                  "orange, interferon (IFN-beta, IFN-gamma)   |   grey, other",
                  fontsize=5.5, color=viz.TEXT_SECONDARY)
    viz.save(fig, F / "fig6_context.png")


# ---------------------------------------------------------------------------
# Fig 7: how independent are the live axes?
# ---------------------------------------------------------------------------
def fig7_collinearity() -> None:
    """Left: the live axes are not independent. Right: that does not by itself make
    their recovery an artefact -- most survive removal of the shared ISG genes."""
    pc, pr = T / "collinearity_signature_corr.csv", T / "collinearity_isg_removed_recovery.csv"
    if not pc.exists() or not pr.exists():
        print("  skipping Fig 7: run 09_collinearity.py")
        return
    R = pd.read_csv(pc, index_col=0)
    d = pd.read_csv(pr)
    gate = pd.read_csv(T / "gate_live_axes.csv")
    live = sorted(gate[gate.live & ~gate.underpowered].cytokine.unique())
    grp = pd.read_csv(T / "collinearity_groups.csv", index_col=0)["group"]
    order = sorted(live, key=lambda c: (grp.get(c, 0), c))

    fig, axes = plt.subplots(1, 2, figsize=(6.9, 3.3), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1, 1.12]})
    ax = axes[0]
    M = R.loc[order, order].to_numpy(dtype=float)
    im = ax.imshow(M, cmap=viz.DIVERGING, norm=viz.signed_norm(1.0), aspect="equal")
    ax.set_xticks(range(len(order)), order, rotation=90, fontsize=6)
    ax.set_yticks(range(len(order)), order, fontsize=6)
    for i in range(len(order)):
        for j in range(len(order)):
            ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=4.4,
                    color=viz.TEXT_PRIMARY if abs(M[i, j]) < 0.6 else viz.SURFACE)
    ax.set_title("signature correlation (log_fc, 6069 shared genes)", fontsize=7)
    viz.bare(ax)
    cb = fig.colorbar(im, ax=ax, shrink=0.62, pad=0.02)
    cb.set_label("Spearman rho", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    cb.outline.set_visible(False)

    ax = axes[1]
    pal = list(viz.SERIES.values())
    sub = d.dropna(subset=["lift_isg_removed"])
    for i, cond in enumerate([c for c in C.CONDITIONS if c in set(sub.condition)]):
        g = sub[sub.condition == cond]
        ax.scatter(g.lift_full, g.lift_isg_removed, s=24, color=pal[i % len(pal)],
                   label=cond, zorder=3, edgecolors=viz.SURFACE, linewidths=0.6)
        for _, r in g.iterrows():
            if r.pct_lift_lost > 70 or r.lift_isg_removed < C.LIVE_LIFT:
                ax.annotate(f" {r.cytokine}", xy=(r.lift_full, r.lift_isg_removed),
                            fontsize=5, color=pal[i % len(pal)], va="center")
    lim = [0.5, max(sub.lift_full.max(), sub.lift_isg_removed.max()) * 2]
    ax.plot(lim, lim, color=viz.TEXT_SECONDARY, lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.axhline(C.LIVE_LIFT, color=viz.TEXT_SECONDARY, lw=0.6)
    ax.annotate(f"{C.LIVE_LIFT:g}x gate", xy=(lim[0] * 1.2, C.LIVE_LIFT), fontsize=5,
                va="bottom", color=viz.TEXT_SECONDARY)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(*lim); ax.set_ylim(*lim)
    ax.set_xlabel("AUPRC lift, full signature")
    ax.set_ylabel("AUPRC lift, IFN-beta-shared genes removed")
    ax.set_title("below the dashed line = lift lost to shared ISG genes", fontsize=7)
    ax.grid(alpha=0.7); ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=6)
    viz.bare(ax)
    fig.suptitle("The live axes are not independent, but their recovery is not "
                 "only shared ISG content", fontsize=8.5)
    viz.save(fig, F / "fig7_collinearity.png")


if __name__ == "__main__":
    viz.use_paper_style()
    F.mkdir(parents=True, exist_ok=True)
    print("building figures")
    fig2_benchmark()
    fig3_specificity()
    fig4_replication()
    fig5_regulators()
    fig6_context()
    fig7_collinearity()
    print(f"\nfigures in {F}")
    print("Fig 1 (study schematic): python 05_figures.py --fig1")


# ---------------------------------------------------------------- Fig 1 ----
# The study schematic. The only figure that shows no data, so it carries no
# palette rules beyond categorical identity: the two sources get the two primary
# hues, derived objects grey, and the post-hoc arm is drawn dashed so the figure
# itself says which branch was not pre-specified.
#
# Box heights are sized from the body text: at this figure height one data unit
# costs ~4.3 units at 6.6 pt / 1.5 spacing, and the title block ~9. So a box needs
# 4.3 * (body lines) + 9, blank lines included. Two drafts of this figure
# overflowed because the estimate was taken from the font size alone.
SRC_A, SRC_B, PROC, OUT, PH = "#257de0", "#f47230", "#55606e", "#00b894", "#8a6d3b"


def fig1_schematic() -> None:
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig, ax = plt.subplots(figsize=(7.6, 7.2))
    ax.set_xlim(-2, 102); ax.set_ylim(0, 145); ax.axis("off")

    def box(x, y, w, h, title, body, color, dashed=False, fc="#ffffff"):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.5,rounding_size=1.4",
            linewidth=1.3, edgecolor=color, facecolor=fc,
            linestyle=(0, (4, 2)) if dashed else "solid", zorder=2))
        ax.text(x + w / 2, y + h - 3.0, title, ha="center", va="top",
                fontsize=8.0, fontweight="bold", color=color, zorder=3)
        if body:
            ax.text(x + w / 2, y + h - 9.0, body, ha="center", va="top",
                    fontsize=6.6, color="#333a44", linespacing=1.5, zorder=3)

    def arrow(x1, y1, x2, y2, color=PROC, dashed=False):
        ax.add_patch(FancyArrowPatch(
            (x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=10,
            linewidth=1.1, color=color, zorder=1, shrinkA=0, shrinkB=0,
            linestyle=(0, (4, 2)) if dashed else "solid"))

    # --- sources (4 body lines -> h 22) ------------------------------------
    box(0, 117, 46, 28, "CRISPRi Perturb-seq screen",
        "Zhu, Dann et al., Cell 2026\n"
        "22M primary human CD4+ T cells\n"
        "12,748 knockdowns  \u00b7  4 donors\n"
        "Rest / Stim8hr / Stim48hr", SRC_A, fc="#f2f7fe")
    box(54, 117, 46, 28, "Human Cytokine Dictionary",
        "Oesinghaus et al., 2025 (preprint)\n"
        "9.7M PBMCs  \u00b7  90 cytokines  \u00b7  24 h\n"
        "CD4 memory T cell response\n"
        "12 donors", SRC_B, fc="#fef5ef")

    # --- derived objects (2 body lines -> h 15) ----------------------------
    box(0, 92, 46, 19, "knockdown \u00d7 gene effect matrix",
        "6,029 / 6,264 / 6,388 knockdowns\n"
        "passing on-target QC per condition", SRC_A)
    box(54, 92, 46, 19, "87 response signatures",
        "\u2264150 genes per direction\n"
        "|log FC| \u2265 0.25,  FDR < 0.05", SRC_B)
    arrow(23, 117, 23, 111.5, SRC_A)
    arrow(77, 117, 77, 111.5, SRC_B)

    # --- scoring (2 body lines -> h 15) ------------------------------------
    box(20, 64, 60, 19, "signed PAGE connectivity score",
        "S < 0   knockdown SUPPRESSES the program\n"
        "S > 0   knockdown ENHANCES or MIMICS it", PROC, fc="#f4f5f7")
    arrow(23, 92, 40, 83.5, SRC_A)
    arrow(77, 92, 60, 83.5, SRC_B)
    ax.text(50, 61.5, "baselines:  Spearman correlation   \u00b7   joint ridge",
            ha="center", va="top", fontsize=6.6, color=PROC, style="italic")

    # --- three arms (6 body lines -> h 26) ---------------------------------
    box(0, 20, 31, 37, "1 \u00b7 benchmark",
        "gold standard FROZEN\nbefore any score existed\n\n"
        "receptors / JAKs / STATs\nmust suppress, brakes\nmust enhance", OUT)
    box(34.5, 20, 31, 37, "2 \u00b7 structure",
        "signature\u2013signature\ncorrelation over the\n6,069 shared genes\n\n"
        "effective dimensionality;\nbreadth diagnostic", OUT)
    box(69, 20, 31, 37, "3 \u00b7 shared component",
        "rescore with the ISG\ncomponent removed\n\n"
        "two definitions:\ngene removal, PC2\n\nPOST-HOC", PH,
        dashed=True, fc="#fdf8ee")
    arrow(40, 64, 15.5, 57.5, PROC)
    arrow(50, 64, 50, 57.5, PROC)
    arrow(60, 64, 84.5, 57.5, PH, dashed=True)

    # --- gates -------------------------------------------------------------
    ax.text(50, 13.5, "two gates, fixed in writing before the first real-data run",
            ha="center", va="top", fontsize=7.2, fontweight="bold", color=PROC)
    ax.text(50, 8.0,
            "power   an axis enters the primary benchmark only with \u2265 3 usable "
            "suppressors    (IL-4, IL-6, IL-21 flagged, not dropped)\n"
            "signal   continue only if \u2265 3 axes exceed 3\u00d7 the random baseline "
            "AUPRC    (8 cleared, so the fallback was retired)",
            ha="center", va="top", fontsize=6.7, color="#333a44", linespacing=2.0)

    fig.savefig(C.RES / "figures" / "fig1_schematic.png", dpi=300,
                bbox_inches="tight")
    fig.savefig(C.RES / "figures" / "fig1_schematic.pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote fig1_schematic")


if __name__ == "__main__" and "--fig1" in __import__("sys").argv:
    fig1_schematic()
