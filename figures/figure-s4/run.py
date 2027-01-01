"""Recreate Supplementary Figure S4 from the per-action browser benchmark.

How do the time and resources needed to open three graph lanes vary with
window width and locus? The grid reports end-to-end time, its final interval,
data requested and observed browser memory for the same local-replay opens.
Each dot summarizes up to three technical repeats in fresh browsers.
"""
import csv
from itertools import product
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "input"
OUTPUT = ROOT / "output"
if not __debug__:
    raise RuntimeError("Run without Python optimization so data checks remain active.")
OUTPUT.mkdir(exist_ok=True)
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "hprc-browser-replay",
        "axes.linewidth": 0.6,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "savefig.facecolor": "white",
    }
)
ink, grey, rule = "#142D42", "#435C73", "#C0CFD9"
widths = (500, 3200, 10000, 50000, 150000)
loci = {
    "MICB": ("MICB (chr6)", "#165C99", "o"),
    "Median": ("Median branch count (chr1)", "#007367", "s"),
    "Maximum": ("Maximum branch count (chr1)", "#A24D14", "^"),
}
ylabel = (
    "Lane display time (ms)",
    "Reply to display (ms)",
    "Graph and index (MiB)",
    "Peak sampled RSS (MiB)",
)

with (INPUT / "steps.tsv").open(encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
# Pan and zoom reuse an open graph. Live requests include network delay.
opens = [r for r in rows if r["mode"] == "replay" and r["action"] == "open"]
cells = {key: [] for key in product(widths, loci)}
trials = set()
for r in opens:
    width, locus, rep = int(r["width"]), r["locus"], int(r["rep"])
    key = width, locus, rep
    if (width, locus) not in cells or rep not in (1, 2, 3) or key in trials:
        raise ValueError(f"Unexpected or duplicate replay open {key}")
    trials.add(key)
    if r["state"] == "error":
        continue  # Time to error is not time to successful display.
    if r["state"] != "ok":
        raise ValueError(f"Unrecognized state for {key}")
    ms, final, rss = map(float, (r["ms"], r["postQueryMs"], r["peakMiB"]))
    graph, index = int(r["graphBytes"]), int(r["indexBytes"])
    if not (
        np.isfinite([ms, final, rss]).all()
        and ms > 0
        and 0 <= final <= ms
        and rss > 0
        and graph > 0
        and index > 0
    ):
        raise ValueError(f"Invalid measurement for {key}")
    cells[width, locus].append([ms, final, (graph + index) / 2**20, rss])
n = sum(len(group) for group in cells.values())
assert (len(rows), len(opens), n) == (159, 45, 39)
assert all(
    len(v) == (0 if locus == "Maximum" and width >= 50000 else 3)
    for (width, locus), v in cells.items()
)
print(
    f"{len(rows)} action rows, {len(opens)} replay opens, {n} successes, "
    f"{len(opens)-n} failed, {45-len(opens)} unrecorded"
)
for key, group in cells.items():
    if len(group) < 3:
        print(f"{key}: {len(group)} of 3 successful opens")
summary = {
    key: np.array([np.min(g, axis=0), np.median(g, axis=0), np.max(g, axis=0)])
    for key, g in cells.items()
    if g
}
# Each width is a category. Offsets separate the three locus markers.
W, H = 183, 133
fig, axes = plt.subplots(2, 2, figsize=(183 / 25.4, 133 / 25.4))
fig.subplots_adjust(
    left=17 / W,
    right=179 / W,
    top=1 - 20 / H,
    bottom=21 / H,
    wspace=20 / 71,
    hspace=20 / 36,
)


def note(x, y, text, color=grey, size=6.6, weight="normal", ha="left"):
    fig.text(
        x / W,
        1 - y / H,
        text,
        color=color,
        fontsize=size,
        fontweight=weight,
        ha=ha,
        va="center",
    )


for x, (name, color, marker) in zip([5, 29, 70], loci.values()):
    fig.add_artist(
        Line2D(
            [x / W],
            [1 - 5.7 / H],
            marker=marker,
            color=color,
            ms=4,
            mew=0,
            ls="none",
            transform=fig.transFigure,
        )
    )
    note(x + 2.7, 5.7, name, ink, 6.8)
note(179, 5.7, "Cold opens  ·  Local replay", ink, 7, "bold", "right")
fig.add_artist(
    Line2D(
        [4 / W, 179 / W],
        [1 - 10 / H] * 2,
        color=rule,
        lw=0.55,
        transform=fig.transFigure,
    )
)

for j, ax in enumerate(axes.flat):
    ax.text(
        -0.183,
        1.128,
        "abcd"[j],
        transform=ax.transAxes,
        color=ink,
        weight="bold",
        fontsize=9,
        va="center",
    )
    ax.set_ylabel(ylabel[j], fontsize=6.9, color=ink, labelpad=3)
    ax.set_xlim(-0.5, 4.5)
    ax.set_xticks(range(5), [f"{w/1000:g}" for w in widths])
    ax.set_xlabel("Window width (kb)", fontsize=6.8, color=ink, labelpad=2.3)
    ax.tick_params(
        axis="both", colors=grey, length=2.4, width=0.55, labelsize=6.6, pad=2.5
    )
    ax.spines[["left", "bottom"]].set_color(grey)
    ax.set_axisbelow(True)
    ax.yaxis.grid(color="#DCE5EC", lw=0.45)
    low = min(a[0, j] for a in summary.values())
    high = max(a[2, j] for a in summary.values())
    # Dot plots can resolve narrow ranges (especially summed RSS) without bars.
    span = max(high - low, high * 0.12, 0.1)
    lo = max(0, low - 0.08 * span)
    hi = high + 0.06 * span
    ticks = MaxNLocator(nbins=6, steps=[1, 2, 5, 10]).tick_values(lo, hi)
    ax.set_yticks(ticks)
    ax.set_ylim(ticks[0], ticks[-1])
    for k, (locus, (_, color, marker)) in enumerate(loci.items()):
        for i, width in enumerate(widths):
            x = i + (k - 1) * 0.21
            key = width, locus
            # Mark failures above the plotting area, never at y=0.
            count = len(cells[key])
            if not count:
                ax.plot(
                    x,
                    1.043,
                    "x",
                    color=color,
                    ms=4,
                    mew=1,
                    clip_on=False,
                    transform=ax.get_xaxis_transform(),
                )
                continue
            if count < 3:
                ax.text(
                    x,
                    1.043,
                    str(count),
                    color=color,
                    weight="bold",
                    fontsize=6.2,
                    ha="center",
                    va="center",
                    transform=ax.get_xaxis_transform(),
                )
            lower, center, upper = summary[key][:, j]
            ax.errorbar(
                x,
                center,
                yerr=[[center - lower], [upper - center]],
                fmt=marker,
                color=color,
                ms=3.5,
                mew=0.7,
                capsize=1.55,
                elinewidth=0.85,
                capthick=0.7,
                zorder=3,
                clip_on=False,
            )
note(
    4,
    H - 7.2,
    "Markers show medians. Whiskers span the minimum to maximum across successful opens.",
    ink,
)
note(179, H - 7.2, f"{n} of 45 planned opens succeeded", ink, 6.6, "bold", "right")
key_note = "Three runs per locus and width."
if any(not group for group in cells.values()):
    key_note += " A cross above the plot marks zero successes."
if any(0 < len(group) < 3 for group in cells.values()):
    key_note = (
        "Counts above plots mark fewer than three successes. Crosses indicate none."
    )
note(4, H - 3.3, key_note)
note(
    179,
    H - 3.3,
    "RSS sums browser processes and can count shared pages twice.",
    ha="right",
)

fig.canvas.draw()
bounds = np.array([ax.get_window_extent().extents for ax in fig.axes]) * 72 / fig.dpi
assert (
    np.ptp(bounds[:, 2] - bounds[:, 0]) < 1.5
    and np.ptp(bounds[:, 3] - bounds[:, 1]) < 1.5
)
assert np.all(abs(bounds[:2, 1] - bounds[2:, 3] - 20 * 72 / 25.4) < 1.5)
assert np.all(abs(bounds[1::2, 0] - bounds[::2, 2] - 20 * 72 / 25.4) < 1.5)
fig.savefig(OUTPUT / "Figure-S4.pdf", dpi=600, metadata={"CreationDate": None})
fig.savefig(OUTPUT / "Figure-S4.svg", dpi=600, metadata={"Date": None})
fig.savefig(OUTPUT / "Figure-S4.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUTPUT / "Figure-S4.png", dpi=300)
plt.close(fig)

print("Figure S4 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
