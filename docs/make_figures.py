"""Regenerate docs/fatigue.png (README figure) and docs/cover.jpg (site cover).

Uses the IBM Plex Mono / Inter fonts if a font directory is passed as argv[1].
"""
import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "examples"))
import fatigue_life as fl
import shaft_shoulder as ex

if len(sys.argv) > 1:
    for f in pathlib.Path(sys.argv[1]).glob("*.ttf"):
        font_manager.fontManager.addfont(str(f))
    plt.rcParams["font.family"] = ["IBM Plex Mono Medium", "DejaVu Sans"]

BG, PAPER, INK, MUTED, LINE = "#111317", "#171a1f", "#eceae4", "#9aa0ab", "#2a2e36"
ORANGE, BLUE, GREEN, PINK = "#fb923c", "#60a5fa", "#4ade80", "#f472b6"
plt.rcParams.update({"figure.facecolor": BG, "axes.facecolor": PAPER, "axes.edgecolor": LINE,
                     "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                     "text.color": INK, "font.size": 10.5, "axes.titlesize": 11.5,
                     "axes.titlecolor": INK, "legend.frameon": False})

d, Kf, Kfs, Se, _ = ex.solve()
Sut, Sy = ex.Sut, ex.Sy
sa, sm = fl.von_mises_stresses(d=d, Ma=ex.Ma, Tm=ex.Tm, Kf=Kf, Kfs=Kfs)


def haigh(ax):
    m = np.linspace(0, Sut, 400)
    ax.plot(m, Se * (1 - m / Sut), color=ORANGE, lw=2, label="Goodman")
    ax.plot(m, Se * (1 - (m / Sut) ** 2), color=BLUE, lw=1.6, label="Gerber")
    my = np.linspace(0, Sy, 400)
    ax.plot(my, Se * np.sqrt(np.clip(1 - (my / Sy) ** 2, 0, None)), color=GREEN, lw=1.6, label="ASME elliptic")
    ax.plot(my, Se * (1 - my / Sy), color=PINK, lw=1.4, ls="--", label="Soderberg")
    ax.plot([0, Sy], [Sy, 0], color=MUTED, lw=1, ls=":", label="first-cycle yield")
    k = 1.5
    ax.plot([0, k * sm * 1.15], [0, k * sa * 1.15], color=LINE, lw=1)
    ax.plot(sm, sa, "o", color=INK, ms=7, zorder=5)
    ax.annotate(f"shaft at d = {d:.1f} mm\nσa' = {sa:.0f}, σm' = {sm:.0f} MPa\nGoodman n = 1.50",
                (sm, sa), xytext=(sm + 60, sa - 95), color=INK, fontsize=9.5,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.set_xlim(0, Sut * 1.02); ax.set_ylim(0, Se * 1.35)
    ax.set_xlabel("mean stress σm' [MPa]"); ax.set_ylabel("alternating stress σa' [MPa]")
    ax.set_title("Fatigue criteria for the shoulder-fillet shaft", loc="left")
    ax.legend(loc="upper right", fontsize=9)


def spectrum(ax_t, ax_h):
    rng = np.random.default_rng(11)
    t = np.arange(600)
    # bending stress at the fillet: up to the design amplitude, plus rare overloads
    amp = sa * (0.55 + 0.45 * np.abs(np.sin(t / 37.0)) + 1.4 * rng.random(t.size) ** 10)
    s = sm + amp * np.where(t % 2 == 0, 1, -1)
    ax_t.plot(t, s, color=ORANGE, lw=0.9)
    ax_t.axhline(sm, color=MUTED, lw=0.8, ls=":")
    ax_t.set_xlim(0, t[-1]); ax_t.set_xlabel("reversal"); ax_t.set_ylabel("σ' [MPa]")
    ax_t.set_title("A variable-amplitude block (300 cycles)", loc="left")
    curve = fl.SNCurve(Sut=Sut, Se=Se)
    cycles = fl.rainflow(s)
    D = fl.miner_damage(cycles, curve)
    a = np.array([0.5 * r for r, m, c in cycles]); w = np.array([c for r, m, c in cycles])
    bins = np.linspace(0, a.max() * 1.05, 24)
    ax_h.hist(a, bins=bins, weights=w, color=BLUE, edgecolor=PAPER)
    thr = Se * (1 - sm / Sut)      # amplitude that just reaches Se after the Goodman mean correction
    ax_h.axvline(thr, color=ORANGE, lw=1.4)
    ax_h.text(thr, ax_h.get_ylim()[1] * 0.92, " damage\n threshold", color=ORANGE, fontsize=9, va="top")
    life = 1 / D if D > 0 else float("inf")
    ax_h.set_title(f"Rainflow + Miner: D = {D:.2e} per block → ≈ {life:,.0f} blocks", loc="left")
    ax_h.set_xlabel("cycle amplitude [MPa]"); ax_h.set_ylabel("cycles")
    return D


fig = plt.figure(figsize=(13, 5.4), dpi=110)
gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1], hspace=0.6, wspace=0.22)
haigh(fig.add_subplot(gs[:, 0]))
D = spectrum(fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1]))
fig.savefig(ROOT / "docs" / "fatigue.png", bbox_inches="tight", facecolor=BG)
print("damage per block", D)

# Cover for the website (1280x720)
fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
fig.text(0.045, 0.93, "fatigue-life  //  shaft at a shoulder fillet, Goodman n = 1.5",
         color=ORANGE, fontsize=15, va="top")
ax = fig.add_axes([0.07, 0.12, 0.5, 0.72]); haigh(ax); ax.set_title("")
ax2 = fig.add_axes([0.64, 0.56, 0.33, 0.28]); ax3 = fig.add_axes([0.64, 0.12, 0.33, 0.28])
spectrum(ax2, ax3); ax2.set_title("variable-amplitude load", loc="left"); ax3.set_title("rainflow count", loc="left")
fig.savefig(ROOT / "docs" / "cover.jpg", facecolor=BG, pil_kwargs={"quality": 88})
