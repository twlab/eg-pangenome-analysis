"""Draw Supplementary Figure S8 after checking the donor bootstrap estimates."""
import csv
import runpy
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "input"
OUTPUT = ROOT / "output"
if not __debug__:
    raise RuntimeError("Run without Python optimization so data checks remain active.")
OUTPUT.mkdir(exist_ok=True)
runpy.run_path(str(ROOT / "verify.py"), run_name="__main__")


def read(name):
    with (INPUT / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


regions = {
    (r["locus"], r["contrast"]): r
    for r in read("regions")
    if r["group"] == "Alu/direct"
}
ctrl = {r["locus"]: r for r in read("controls")}
splt = {(r["locus"], r["split"]): r for r in read("split_sites") if int(r["selected"])}
new = [k for k in ctrl if (k, "test") in splt]
old = [k for k in ctrl if k not in new]
order = new + old
assert len(new) == 5 and len(old) == 3 and new[0] == "chr5:3995080"
site = [r for r in read("site_means") if r["locus"] == new[0]]


def dist(r):
    return int(r["distance"]) * (-1 if r["side"] == "left" else 1)


assert len(site) == 8 and all(int(r["n"]) == 80 for r in site)
navy = "#16334B"
grey = "#4A6478"
muted = "#A5B8C5"
blue = "#1164A1"
rust = "#BA4D21"
teal = "#00786D"
light = "#E4EBF0"
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "xtick.major.size": 2.5,
        "ytick.major.size": 0,
        "xtick.major.width": 0.6,
        "text.color": navy,
        "axes.edgecolor": grey,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "20E-S8",
        "legend.frameon": False,
    }
)
# Keep the wider fallback font clear of the adjacent donor counts.
label_scale = 0.94 if FontProperties().get_name() == "DejaVu Sans" else 1.0
fig = plt.figure(figsize=(183 / 25.4, 161 / 25.4))
gs = fig.add_gridspec(
    2, 2, left=0.018, right=0.972, top=0.888, bottom=0.081, wspace=0.077, hspace=0.53
)
a, b, c, d = [fig.add_subplot(g) for g in gs]


def note(ax, x, y, t, **kw):
    # x is in points from the y-axis. y is in data units.
    width = ax.get_position().width * fig.get_figwidth() * 72
    ax.text(
        (87 + x) / width,
        y,
        t,
        transform=ax.get_yaxis_transform(),
        va="center",
        clip_on=False,
        **kw,
    )


def head(ax, letter, column, nkey, xlim, xticks, label, count=8):
    width = ax.get_position().width * fig.get_figwidth() * 72
    height = ax.get_position().height * fig.get_figheight() * 72
    extent = (xlim[0] - 87 * (xlim[1] - xlim[0]) / (width - 87), xlim[1])
    ax.spines.bottom.set_bounds(*xlim)
    ax.set(
        yticks=[], xlim=extent, xticks=xticks, ylim=(-0.55, count - 0.45), xlabel=label
    )
    ax.xaxis.labelpad = 3
    ax.xaxis.label.set_x(0.5 + 43.5 / width)
    ax.text(
        0,
        1 + 27 / height,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="center",
        weight="bold",
        color=navy,
        fontsize=9,
    )
    for x, heading, align in [(0, column, "left"), (80, nkey, "right")]:
        ax.text(
            x / width,
            1 + 11 / height,
            heading,
            transform=ax.transAxes,
            ha=align,
            va="center",
            color=grey,
            fontsize=6.4,
        )
    for x in xticks:
        lines = [(-0.55, 2.5), (3.5, 7.55)] if ax is a else [ax.get_ylim()]
        for lo, hi in lines:
            ax.plot(
                [x, x],
                [lo, hi],
                color=muted if x == 0 else light,
                lw=0.75 if x == 0 else 0.42,
                zorder=0,
            )
    if ax in (a, b):
        ax.axhline(2.5, xmin=0, xmax=1, lw=0.6, clip_on=False, color=muted)


def legend(ax, names, colors, markers, opens=(False, False)):
    items = [
        Line2D(
            [],
            [],
            marker=m,
            ms=3.4,
            mec=co,
            mfc="white" if op else co,
            linestyle="None",
            label=l,
        )
        for co, m, l, op in zip(colors, markers, names, opens)
    ]
    ax.legend(
        handles=items,
        loc="center left",
        bbox_to_anchor=(
            85 / (ax.get_position().width * fig.get_figwidth() * 72),
            1 + 11 / (ax.get_position().height * fig.get_figheight() * 72),
        ),
        ncol=2,
        borderaxespad=0,
        borderpad=0,
        handlelength=1,
        handletextpad=0.35,
        columnspacing=1.2,
        fontsize=6.5,
    )


def dot(ax, r, y, color, marker, openmark=False, fld="mean"):
    m, l, h = [float(r[z]) for z in (fld, "low", "high")]
    assert l <= m <= h
    ax.errorbar(
        m,
        y,
        xerr=[[m - l], [h - m]],
        fmt=marker,
        ms=3.5,
        mew=0.84,
        mfc="white" if openmark else color,
        elinewidth=0.8,
        capsize=1.6,
        color=color,
        zorder=4,
    )


def row(ax, k, y, n):
    note(ax, -87, y, k, fontsize=6.7 * label_scale, weight="bold" if k == new[0] else "normal")
    note(ax, -7, y, n, fontsize=6.4 * label_scale, ha="right", color=grey)


head(
    a,
    "a",
    "GRCh38 junction",
    "n",
    (-10, 28),
    [-10, 0, 10, 20],
    "Alu minus direct (percentage points)",
)
head(
    b,
    "b",
    "GRCh38 junction",
    "n / n",
    (-8, 16),
    [-5, 0, 5, 10, 15],
    "Excess absolute difference (percentage points)",
)
head(
    c,
    "c",
    "Site (bp)",
    "n",
    (0, 46),
    [0, 10, 20, 30, 40],
    "Alu minus direct (percentage points)",
)
head(
    d,
    "d",
    "GRCh38 junction",
    "n / n",
    (-6, 48),
    [0, 10, 20, 30, 40],
    "Alu minus direct (percentage points)",
    5,
)
legend(a, ["1–300 bp", "301–1,000 bp"], [blue, rust], ["o", "D"])
legend(c, ["Stable", "Boundary-sensitive"], [blue, rust], ["o", "D"], [False, True])
legend(d, ["Discovery", "Held out"], [rust, blue], ["D", "o"])
note(c, -25, 8.16, "Mean (pp)", ha="right", color=grey, fontsize=6.4)
note(b, 0, 8.16, "Alu/direct vs direct/direct", color=grey, fontsize=6.5)
for j, k in enumerate(order):
    y = 7 - j
    p = regions[k, "near5"]
    q = regions[k, "outer5"]
    good = int(p["n"]) >= 10
    row(a, k, y, p["n"])
    if good:
        assert q["n"] == p["n"]
        dot(a, p, y + 0.17, blue, "o")
        dot(a, q, y - 0.17, rust, "D")
    else:
        a.text(
            1.5,
            y,
            "Too few donors",
            color=grey,
            fontsize=6.6,
            va="center",
            style="italic",
        )
    u = ctrl[k]
    row(b, k, y, u["n_Alu"] + " / " + u["n_direct"])
    dot(b, u, y, teal, "s", fld="difference")
    if k in new:
        first, other = [splt[k, t] for t in ("discovery", "test")]
        assert (
            first["graph_cpg"] == other["graph_cpg"]
            and min(int(first["n"]), int(other["n"])) >= 5
        )
        row(d, k, 4 - j, first["n"] + " / " + other["n"])
        dot(d, first, 4 - j + 0.14, rust, "D")
        dot(d, other, 4 - j - 0.14, blue, "o")
for i, r in enumerate(sorted(site, key=dist)):
    y = 7 - i
    sensitive = dist(r) == -5
    assert sensitive == (r["graph_cpg"] == splt[new[0], "test"]["graph_cpg"])
    note(
        c,
        -87,
        y,
        format(dist(r), "+d").replace("-", "−"),
        color=rust if sensitive else navy,
        fontsize=7,
    )
    note(
        c,
        -25,
        y,
        f"{float(r['mean']):+.1f}",
        ha="right",
        fontsize=6.7,
        color=rust if sensitive else navy,
    )
    note(c, -7, y, r["n"], ha="right", fontsize=6.4, color=grey)
    dot(c, r, y, rust if sensitive else blue, "D" if sensitive else "o", sensitive)
fig.canvas.draw()
# Matching column edges and row edges on the 2 by 2 grid.
a, b, c, d = [ax.get_window_extent().extents * 72 / fig.dpi for ax in fig.axes]
for top, bottom in ((a, c), (b, d)):
    assert np.max(np.abs(top[::2] - bottom[::2])) < 1.5 and top[1] > bottom[3]
for left, right in ((a, b), (c, d)):
    assert np.max(np.abs(left[1::2] - right[1::2])) < 1.5 and left[2] < right[0]
fig.savefig(OUTPUT / "Figure-S8.pdf", dpi=600, metadata={"CreationDate": None})
fig.savefig(OUTPUT / "Figure-S8.svg", dpi=600, metadata={"Date": None})
fig.savefig(OUTPUT / "Figure-S8.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUTPUT / "Figure-S8.png", dpi=300)
plt.close(fig)

print("Figure S8 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
