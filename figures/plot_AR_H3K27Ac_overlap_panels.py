#!/usr/bin/env python3
"""AR / H3K27Ac overlap panels (Activation and Repression, timepoints I and II).

Replaces the version with eight dashed connector arrows. The arrows existed
because the bars and the Venns used unrelated palettes, so nothing linked a bar
segment to the circle it referred to. They are unnecessary: the light-blue
AR/H3K27Ac segment of each bar IS the corresponding Venn circle --

    D  8,038 = 5,315 + 2,723      4,527 = 1,804 + 2,723
    E  7,965 = 7,452 +   513      1,439 =   926 +   513
    F  5,732 = 1,292 + 4,440      9,704 = 5,264 + 4,440
    G  4,105 = 2,828 + 1,277      4,924 = 3,647 + 1,277

-- and the intersection is the A(I)/R(I)/A(II)/R(II) site count used throughout
the paper. Giving each circle the colour of its own bar makes the link explicit,
so the arrows go.

Counts were read from the published panels; they are not recomputed here.

Two other changes. The AR-only segment (27,000-80,000) dwarfed the categories
that carry the information (hundreds to thousands), so the bars use a square-root
height scale - areas stay honestly ordered while the small segments stay legible,
and every count is printed. And one legend serves all four panels instead of two
clipped copies.

Palette matches the Figure 1 and Figure 5 replots.
"""
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.lines import Line2D

C_K27 = "#1F4E79"   # H3K27Ac only      (deep marine)
C_BOTH = "#7FB2D5"  # AR / H3K27Ac      (mid marine)
C_AR = "#C9A7D8"    # AR only           (soft orchid)
INK = "#1f2328"

# panel, title, left col label, right col label, bottom labels, set label,
# (K27only, both, ARonly) per column, (leftOnly, inter, rightOnly)
PANELS = [
 ("D", "Activation", "DHT-Up",   "Enz-Down", ("DHT","DHT"), "A(I)",
  (1780, 8038, 75931), (185, 4527, 79442), (5315, 2723, 1804)),
 ("E", "Repression", "DHT-Down", "Enz-Up",   ("DHT","Enz"), "R(I)",
  (10124, 7965, 76004), (1491, 1439, 30736), (7452, 513, 926)),
 ("F", "Activation", "DHT-Up",   "Enz-Down", ("DHT","DHT"), "A(II)",
  (1443, 5732, 78237), (4064, 9704, 74265), (1292, 4440, 5264)),
 ("G", "Repression", "DHT-Down", "Enz-Up",   ("DHT","Enz"), "R(II)",
  (5375, 4105, 79867), (8510, 4924, 27251), (2828, 1277, 3647)),
]

def fmt(n): return f"{n:,}"
sq = np.sqrt                      # height scale

fig, axes = plt.subplots(1, 4, figsize=(16.5, 5.0), facecolor="white")

for ax, (key, title, lcol, rcol, bot, setlab, L, R, venn) in zip(axes, PANELS):
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    ax.text(0.02, 1.06, key, transform=ax.transAxes, fontsize=20,
            fontweight="bold", color=INK, va="top")
    ax.text(2.5, 9.45, title, fontsize=15, fontweight="bold", color=INK, ha="center")
    ax.text(2.5, 8.55, "H3K27Ac", fontsize=13, fontweight="bold", color=INK, ha="center")
    ax.plot([0.75, 4.25], [8.30, 8.30], color=INK, lw=1.1)

    # ---- stacked bars, square-root height scale
    # scale on the summed roots, not the root of the sum, or the stack overflows
    HMAX, BASE = 5.55, 1.45
    scale = HMAX / max(sum(sq(v) for v in L), sum(sq(v) for v in R))
    for col, (vals, xc, head) in enumerate(((L, 1.45, lcol), (R, 3.55, rcol))):
        ax.text(xc, 7.42, head, fontsize=10.5, fontweight="bold", color=INK, ha="center")
        y = BASE
        for v, c in zip(vals[::-1], (C_AR, C_BOTH, C_K27)):
            h = sq(v) * scale
            ax.add_patch(Rectangle((xc-0.60, y), 1.20, h, facecolor=c,
                                   edgecolor="white", lw=1.0, zorder=2))
            y += h
        y = BASE
        for v, c in zip(vals[::-1], (C_AR, C_BOTH, C_K27)):
            h = sq(v) * scale
            if h > 0.40:
                ax.text(xc, y + h/2, fmt(v), fontsize=9, fontweight="bold",
                        color="white" if c == C_K27 else INK,
                        ha="center", va="center", zorder=3)
            else:
                ax.text(xc, y + h + 0.08, fmt(v), fontsize=9, fontweight="bold",
                        color=INK, ha="center", va="bottom", zorder=3)
            y += h
        ax.text(xc, 0.95, bot[col], fontsize=12, fontweight="bold",
                color=INK, ha="center")
    ax.plot([0.75, 4.25], [0.74, 0.74], color=INK, lw=1.1)
    ax.text(2.5, 0.12, "AR", fontsize=13, fontweight="bold", color=INK, ha="center")

    # ---- Venn, areas proportional to counts, coloured like the bars
    lo, it, ro = venn
    A, B = lo + it, it + ro
    k = 1.85 / np.sqrt(max(A, B))
    rA, rB = k*np.sqrt(A), k*np.sqrt(B)
    target = it * k * k                      # intersection in plot-area units
    def lens(d):
        if d >= rA + rB: return 0.0
        if d <= abs(rA - rB): return np.pi * min(rA, rB)**2
        a = (rA*rA - rB*rB + d*d) / (2*d); b = d - a
        return (rA*rA*np.arccos(np.clip(a/rA, -1, 1)) - a*np.sqrt(max(rA*rA-a*a, 0))
                + rB*rB*np.arccos(np.clip(b/rB, -1, 1)) - b*np.sqrt(max(rB*rB-b*b, 0)))
    lo_d, hi_d = abs(rA-rB) + 1e-6, rA + rB - 1e-6
    d = brentq(lambda x: lens(x) - target, lo_d, hi_d) if lens(lo_d) > target > lens(hi_d) else lo_d
    cx, cy = 7.75, 4.6
    xA, xB = cx - d/2, cx + d/2
    ax.add_patch(Circle((xA, cy), rA, facecolor=C_BOTH, alpha=.55,
                        edgecolor="#4a7fa5", lw=1.2, zorder=2))
    ax.add_patch(Circle((xB, cy), rB, facecolor=C_BOTH, alpha=.55,
                        edgecolor="#4a7fa5", lw=1.2, zorder=2))
    ax.text(xA - rA*0.45, cy, fmt(lo), fontsize=10.5, fontweight="bold",
            color=INK, ha="center", va="center", zorder=4)
    ax.text(xB + rB*0.45, cy, fmt(ro), fontsize=10.5, fontweight="bold",
            color=INK, ha="center", va="center", zorder=4)
    ax.text((xA+rA + xB-rB)/2, cy, fmt(it), fontsize=12, fontweight="bold",
            color="#0d2f4a", ha="center", va="center", zorder=4)
    ax.text(cx, cy - max(rA, rB) - 0.45, setlab, fontsize=14, fontweight="bold",
            color=INK, ha="center")
    ax.text(cx, cy + max(rA, rB) + 0.30, "AR ∩ H3K27Ac", fontsize=10.5,
            style="italic", color="#5b6672", ha="center")

handles = [Line2D([], [], marker="s", ls="", ms=12, color=c, label=l)
           for c, l in ((C_K27, "H3K27Ac"), (C_BOTH, "AR / H3K27Ac"), (C_AR, "AR"))]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
           bbox_to_anchor=(.5, -.015), prop={"weight": "bold", "size": 13})
fig.tight_layout(rect=(0, .055, 1, .96), w_pad=1.6)
for ext in ("pdf", "png"):
    fig.savefig(f"AR_H3K27Ac_overlap_panels.{ext}", dpi=300, facecolor="white")
print("wrote AR_H3K27Ac_overlap_panels.pdf / .png")
for key, _, _, _, _, s, L, R, v in PANELS:
    assert L[1] == v[0] + v[1] and R[1] == v[2] + v[1], key
    print(f"  {key}  {s:6} check: {L[1]:,} = {v[0]:,}+{v[1]:,}   {R[1]:,} = {v[2]:,}+{v[1]:,}  OK")
