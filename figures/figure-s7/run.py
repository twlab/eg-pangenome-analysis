"""Recreate Supplementary Figure S7 from paired PTPRN2 methylation measurements."""
import csv
import runpy
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon, Rectangle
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
    with (INPUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


K = "chr7:157558083"
F = "179112244+:28/179112245+:1"
rows = lambda k: [r for r in read(k + ".tsv") if r["locus"] == K]
panels = ["initial", "additional"]
navy = "#16334B"
grey = "#456074"
muted = "#BCCAD3"
blue = "#14619C"
rust = "#BB5026"
accent = "#694994"
green = "#08756C"
col = [blue, rust]
mk = ["o", "D"]
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.size": 2.3,
        "ytick.major.size": 2.3,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "text.color": navy,
        "axes.edgecolor": grey,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "20C-S7",
        "legend.frameon": False,
    }
)
fig = plt.figure(figsize=(183 / 25.4, 159 / 25.4))
gs = fig.add_gridspec(
    3,
    2,
    height_ratios=[0.90, 1.08, 1.05],
    left=0.104,
    right=0.973,
    top=0.939,
    bottom=0.087,
    hspace=0.62,
    wspace=0.47,
)
a, b, c, d = [fig.add_subplot(g) for g in (gs[0, :], gs[1, :], gs[2, 0], gs[2, 1])]


def panel_label(ax, letter):
    width = ax.get_position().width * fig.get_figwidth() * 72
    h = ax.get_position().height * fig.get_figheight() * 72
    ax.text(
        -37 / width,
        1 + 8 / h,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        weight="bold",
        fontsize=9,
    )


def interval(ax, x, y, low, high, i, horiz=False):
    assert low <= y <= high
    err = [[y - low], [high - y]]
    style = dict(
        fmt=mk[i],
        ms=3.5,
        capsize=1.65,
        capthick=0.68,
        elinewidth=0.78,
        color=col[i],
        zorder=4,
    )
    if horiz:
        ax.errorbar(y, x, xerr=err, **style)
    else:
        ax.errorbar(x, y, yerr=err, **style)


def num(r):
    return (float(r[t]) for t in ("delta", "low", "high"))


panel_label(a, "a")
a.axis("off")
a.set(xlim=(-85, 935), ylim=(-14, 100))
a.add_patch(
    Polygon(
        [(635, 59), (935, 59), (600, 30), (300, 30)], closed=True, color="#ECF1F5", lw=0
    )
)
a.add_patch(Rectangle((0, 30), 300, 29, facecolor="#ECF1F5", lw=0))
a.add_patch(Rectangle((300, 59), 335, 27, facecolor="#EFE8F7", lw=0))
a.add_patch(Rectangle((315, 55), 320, 4, facecolor=accent, lw=0))
a.text(
    475,
    94,
    "AluYb8   ·   320 bp of 335 bp",
    ha="center",
    va="center",
    color=accent,
    weight="bold",
)
export = read("chr7.tsv")
for i, (label, start, size, base, name) in enumerate(
    [
        ("HG00438#2", 159919250, 935, 59, "Alu present"),
        ("HG00438#1", 157945189, 600, 1, "Direct"),
    ]
):
    a.text(-8, base + 12, name, va="center", ha="right", weight="bold", fontsize=6.6)
    a.hlines([base, base + 26], 0, size, colors=[grey, muted], lw=[0.75, 0.46])
    a.vlines(0, base, base + 26, color=grey, lw=0.6)
    for y, t in [(base, "0"), (base + 26, "100%")]:
        a.text(-9, y, t, va="center", ha="right", fontsize=6.1, color=grey)
    for r in export:
        if r["path"] != label:
            continue
        x = int(r["native_c_1based"]) - start + 0.5
        pct = float(r["ont_5mc_percent"])
        assert 0 < x < size and 0 <= pct <= 100
        hot = r["ref_pair_start_1based"] == "157558159"
        color = rust if hot else accent if r["context"] == "native" else blue
        a.vlines(x, base, base + 0.26 * pct, color=color, lw=1.65 if hot else 0.87)
        if hot:
            assert x == [710.5, 375.5][i]
            a.text(
                x,
                base + 31 if i == 0 else -10,
                f"{pct:.1f}%",
                color=rust,
                weight="bold",
                ha="center",
                va="bottom",
            )
    a.vlines(size - 300, base - 2, base + 26, color=grey, lw=0.5, ls=(0, (2, 2)))
a.plot([710.5, 375.5], [58, 28], ls=(0, (2, 2)), color=rust, lw=0.8)
a.plot([739, 789], [10, 10], lw=1.2, color=navy)
a.text(764, 17, "50 bp", ha="center")
a.text(935, 93, "CpG at +76 bp", color=rust, ha="right", weight="bold")
panel_label(b, "b")
sites = rows("sites")
coords = lambda r: int(r["distance_min"]) * (-1 if r["side"] == "left" else 1)
xs = sorted({coords(r) for r in sites})
assert len(xs) == 21 and len(sites) == 42
b.axhline(0, color=grey, lw=0.65)
b.axvline(5.5, color=grey, ls="--", lw=0.75)
b.axvspan(8.54, 9.46, color="#F8EBDC", lw=0, zorder=-1)
for r in sites:
    i = panels.index(r["panel"])
    assert r["distance_min"] == r["distance_max"] and int(r["n"]) == (
        [31, 75][i] if not (i == 1 and coords(r) == 281) else 72
    )
    interval(b, xs.index(coords(r)) + (i - 0.5) * 0.32, *num(r), i)
b.set(
    xticks=range(len(xs)),
    xticklabels=[f"{x:+d}".replace("-", "−") for x in xs],
    xlim=(-0.6, len(xs) - 0.4),
    ylim=(-13, 42),
    yticks=[-10, 0, 10, 20, 30, 40],
)
b.tick_params(axis="x", labelsize=6.25)
b.get_xticklabels()[9].set_color(rust)
b.get_xticklabels()[9].set_weight("bold")
b.set_ylabel("Difference (pp)")
b.set_xlabel("Distance from the insertion boundary (bp, sites equally spaced)")
b.text(5.25, 35, "Boundary", ha="right", va="center", color=grey, fontsize=6.5)
b.legend(
    handles=[
        Line2D([], [], marker=mk[i], color=col[i], ms=4, ls="", label=t)
        for i, t in enumerate(["Initial   (31 donors)", "Additional   (75 donors)"])
    ],
    loc="upper right",
    ncol=2,
    handlelength=0.7,
    borderaxespad=0.3,
    columnspacing=1.2,
)
panel_label(c, "c")
c.plot([0, 100], [0, 100], lw=0.7, ls=(0, (3, 2)), c=grey, zorder=0)
for i, panel in enumerate(panels):
    rr = [r for r in rows("cpg") if r["graph_cpg"] == F and r["panel"] == panel]
    assert len(rr) == len({r["sample"] for r in rr}) == [31, 75][i]
    c.scatter(
        [float(r["D"]) for r in rr],
        [float(r["I"]) for r in rr],
        s=12,
        marker=mk[i],
        color=col[i],
        edgecolor="white",
        lw=0.35,
        alpha=0.85,
    )
c.set(
    xlim=(-2, 102),
    ylim=(-2, 102),
    xlabel="Direct haplotype (%)",
    ylabel="Alu-bearing haplotype (%)",
    xticks=range(0, 101, 20),
    yticks=range(0, 101, 20),
)
assert (
    sum(float(r["I"]) > float(r["D"]) for r in rows("cpg") if r["graph_cpg"] == F)
    == 101
)
c.text(97, 10, "101 of 106 higher with Alu", ha="right", va="center", fontsize=6.4)
panel_label(d, "d")
for j, (key, label) in enumerate(
    zip(
        ["all", "near", "without_focal", "outer"],
        ["+76 bp", "1–300 bp", "Excluding +76", "301–1,000 bp"],
    )
):
    for i, panel in enumerate(panels):
        data = rows("focal" if j == 0 else "regions")
        (r,) = [
            r
            for r in data
            if r["panel"] == panel and r.get("subset", r.get("comparison")) == key
        ]
        assert int(r["n"]) == [31, 75][i]
        interval(d, 3 - j + (0.5 - i) * 0.33, *num(r), i, horiz=True)
    d.text(-2.8, 3 - j, label, ha="right", va="center", fontsize=6.6)
d.axvline(0, lw=0.7, c=grey)
d.set(
    xlim=(-2, 39),
    ylim=(-0.52, 3.52),
    yticks=[],
    xticks=[0, 10, 20, 30],
    xlabel="Mean paired difference (pp)",
)
d.spines.left.set_visible(False)
fig.canvas.draw()
# The upper panels span both columns of the bottom row.
top, middle, left, right = [
    ax.get_window_extent().extents * 72 / fig.dpi for ax in fig.axes
]
assert np.ptp([top[0], middle[0], left[0]]) < 1.5
assert np.ptp([top[2], middle[2], right[2]]) < 1.5
assert np.max(np.abs(left[1::2] - right[1::2])) < 1.5
assert left[2] < right[0] and top[1] > middle[3] and middle[1] > left[3]
fig.savefig(OUTPUT / "Figure-S7.pdf", dpi=600, metadata={"CreationDate": None})
fig.savefig(OUTPUT / "Figure-S7.svg", dpi=600, metadata={"Date": None})
fig.savefig(OUTPUT / "Figure-S7.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUTPUT / "Figure-S7.png", dpi=300)
plt.close(fig)

print("Figure S7 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
