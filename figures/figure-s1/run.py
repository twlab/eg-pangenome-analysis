"""Supplementary Figure S1. Sensitivity of methylation profiles to sample selection."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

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
        "svg.hashsalt": "eg3-19x",
        "axes.linewidth": 0.6,
        "savefig.facecolor": "white",
    }
)
ink, grey, pale, rule = "#142D42", "#455F76", "#F2F6F8", "#B9C9D5"
purple, ochre, green, blue = "#653598", "#A14813", "#006F67", "#165C99"


def rows(name):
    with (INPUT / ("Source-S1" + name + ".tsv")).open(
        encoding="utf-8", newline=""
    ) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def txt(ax, x, y, v, sz=6.7, col=ink, bold=False, h="left", **kw):
    ax.text(
        x,
        y,
        str(v),
        ha=h,
        va="center",
        fontsize=sz,
        color=col,
        fontweight="bold" if bold else "normal",
        **kw,
    )


def line(ax, x, y, X, Y, col=rule, width=0.5):
    ax.plot([x, X], [y, Y], color=col, lw=width, solid_capstyle="butt", zorder=1)


def point(ax, x, y, col, shape="o", size=3.9, open=False):
    ax.plot(
        x,
        y,
        marker=shape,
        ms=size,
        mfc="white" if open else col,
        mec=col,
        mew=0.8,
        linestyle="none",
        zorder=2,
    )


def panel(ax, letter):
    txt(ax, 0, 2, letter, 9, ink, True)


def loc(l):
    chrom, n = l.split(":")
    return f"{chrom}:{int(n):,}"


def pct(v):
    return f"{float(v):+.1f}".replace("-", "−")


transfers, sites, fresh = (rows(t) for t in "abc")
assert [len(rs) for rs in (transfers, sites, fresh)] == [7, 15, 16]
neg = [r["locus"] for r in transfers]
assert len(set(neg)) == 7 and all(float(r["initial_percent"]) < 0 for r in transfers)
assert [int(r["rank"]) for r in fresh] == list(range(1, 17))
for records in (transfers, fresh):
    scores = [float(r["initial_percent"]) for r in records]
    assert scores == sorted(scores)
assert {r["locus"] for r in sites} == {"chr7:158151468", "chr16:12689401"}

assert sum(float(r["new_percent"]) > float(r["initial_percent"]) for r in fresh) == 8
assert all(min(int(r[k]) for k in ("n_new_A", "n_new_B")) >= 6 for r in fresh)
for locus in {r["locus"] for r in sites}:
    sub = [r for r in sites if r["locus"] == locus]
    for g in ("A", "B"):
        v = np.array([float(r["mean_" + g]) for r in sub])
        assert np.allclose(v - v.mean(), [float(r["centered_" + g]) for r in sub])
    initial = next(
        float(r["initial_percent"]) for r in transfers if r["locus"] == locus
    )
    assert np.isclose(sum(float(r["gain_contribution"]) for r in sub) * 100, initial)
sizes = [65, 55, 43]
H = sum(sizes) + 16
fig, (a, b, c) = plt.subplots(
    3, 1, figsize=(183 / 25.4, H / 25.4), gridspec_kw={"height_ratios": sizes}
)
fig.subplots_adjust(
    left=4 / 183,
    right=179 / 183,
    top=1 - 3 / H,
    bottom=3 / H,
    hspace=5 / np.mean(sizes),
)
for ax, height in zip((a, b, c), sizes):
    ax.set_xlim(0, 175)
    ax.set_ylim(height, 0)
    ax.set_axis_off()
panel(a, "a")
point(a, 107, 2, ochre, open=True)
txt(a, 109.5, 2, "Initial A", 6.5, ochre, True)
point(a, 129, 2, blue, "D", 3.1)
txt(a, 131.5, 2, "New A, same B", 6.5, blue, True)


def x(v):
    return 49 + (v + 1.25) * 40


for j, l in enumerate(neg):
    if j % 2 == 0:
        a.add_patch(
            Rectangle(
                (0, 13.4 + j * 6.5),
                175,
                6.5,
                facecolor=pale,
                edgecolor="none",
                zorder=0,
            )
        )
for xx, cap, h in [
    (0, "GRCh38 boundary", "left"),
    (37.5, "A / B", "center"),
    (118, "A′", "right"),
    (135, "Initial", "right"),
    (152, "Refit", "right"),
    (174, "ΔRMSE", "right"),
]:
    txt(a, xx, 9.9, cap, 6.55, grey, True, h)
for v in [-125, -100, -75, -50, -25, 0, 25]:
    line(
        a,
        x(v / 100),
        13,
        x(v / 100),
        59,
        ink if v == 0 else rule,
        0.72 if v == 0 else 0.4,
    )
    txt(a, x(v / 100), 9.9, str(v).replace("-", "−"), 6.25, grey, False, "center")
for j, l in enumerate(neg):
    r = transfers[j]
    y = 16.65 + j * 6.5
    u, v = [float(r[k]) / 100 for k in ("initial_percent", "refit_percent")]
    assert -1.25 <= min(u, v) < max(u, v) <= 0.25
    txt(a, 0, y, loc(l), 6.75, ink, True)
    txt(a, 37.5, y, r["n_A"] + " / " + r["n_B"], 6.55, grey, False, "center")
    line(a, x(u), y - 0.55, x(v), y + 0.55, grey, 0.7)
    point(a, x(u), y - 0.55, ochre, open=True)
    point(a, x(v), y + 0.55, blue, "D", 3.1)
    txt(a, 118, y, r["n_new_A"], 6.6, ink, False, "right")
    txt(a, 135, y, pct(r["initial_percent"]), 6.7, ochre, True, "right")
    txt(a, 152, y, pct(r["refit_percent"]), 6.7, blue, True, "right")
    txt(a, 174, y, f"{float(r['delta_RMSE_pp']):+.2f}", 6.7, ink, False, "right")
line(a, 0, 59, 175, 59)
txt(a, 0, 63, "A′ = additional A samples", 6.15, grey)
txt(a, 79, 63, "Reduction in squared error (%)", 6.6, ink, False, "center")
txt(a, 174, 63, "Initial ΔRMSE in percentage points", 6.1, grey, False, "right")
panel(b, "b")
point(b, 101, 2, purple, "s", 3.5)
txt(b, 103.5, 2, "A · primary length", 6.5, purple, True)
point(b, 135, 2, green)
txt(b, 137.5, 2, "B · other length", 6.5, green, True)
for left, l in [(0, "chr7:158151468"), (90, "chr16:12689401")]:
    sub = [s for s in sites if s["locus"] == l]
    r = sub[0]
    assert [int(t["site"]) for t in sub] == list(range(1, len(sub) + 1))
    assert np.isclose(
        np.corrcoef([[float(t["centered_" + g]) for t in sub] for g in ["A", "B"]])[
            0, 1
        ],
        float(r["site_mean_r"]),
    )
    txt(b, left, 9, loc(l), 7, ink, True)
    txt(
        b,
        left + 85,
        9,
        "r = "
        + f"{float(r['site_mean_r']):.2f}".replace("-", "−")
        + "   ·   "
        + r["bp_A"]
        + " / "
        + r["bp_B"]
        + " bp",
        6.5,
        grey,
        False,
        "right",
    )

    def by(v):
        return 23.6 - 1.14 * v

    for v in [-16, -8, 0, 8]:
        txt(b, left + 6.4, by(v), str(v).replace("-", "−"), 6.1, grey, False, "right")
        line(
            b,
            left + 8,
            by(v),
            left + 84,
            by(v),
            ink if not v else rule,
            0.65 if not v else 0.38,
        )
    for j, t in enumerate(sub):
        px = left + 8 + (j + 0.5) * 76 / len(sub)
        ya = by(float(t["centered_A"]))
        yb = by(float(t["centered_B"]))
        line(b, px - 0.65, ya, px + 0.65, yb, grey, 0.62)
        point(b, px - 0.65, ya, purple, "s", 3.5)
        point(b, px + 0.65, yb, green)
        txt(b, px, 46, j + 1, 6.25, grey, False, "center")
txt(b, 0, 52.4, "Mean centered methylation (percentage points)", 6.55, grey)
txt(b, 175, 52.4, "Matched CpG in graph order", 6.55, grey, False, "right")
panel(c, "c")
point(c, 105, 2, ink, open=True)
txt(c, 107.5, 2, "Initial A and B", 6.5, ink, True)
point(c, 136, 2, blue, "D", 3.1)
txt(c, 138.5, 2, "New A and B", 6.5, blue, True)


def cy(v):
    return 30 - 25 * v


for v in [0, 0.2, 0.4, 0.6, 0.8]:
    line(c, 10, cy(v), 174, cy(v), ink if v == 0 else rule, 0.65 if v == 0 else 0.38)
    txt(c, 8, cy(v), int(v * 100), 6.15, grey, False, "right")
for j, r in enumerate(fresh):
    pos = 15 + j * 10.22
    w = cy(float(r["initial_percent"]) / 100)
    z = cy(float(r["new_percent"]) / 100)
    assert 7 <= min(w, z) and max(w, z) <= 34
    line(c, pos - 0.72, w, pos + 0.72, z, grey, 0.75)
    point(c, pos - 0.72, w, ink, open=True)
    point(c, pos + 0.72, z, blue, "D", 3.1)
    txt(c, pos, 37, j + 1, 6.2, grey, False, "center")
txt(c, 0, 41.5, "Reduction in squared error (%)", 6.55, grey)
txt(c, 175, 41.5, "Loci ranked by initial score", 6.55, grey, False, "right")
fig.canvas.draw()
boxes = np.array([ax.get_window_extent().extents for ax in fig.axes]) * 72 / fig.dpi
assert boxes.shape == (3, 4) and np.all(np.ptp(boxes[:, [0, 2]], axis=0) < 1.5)
assert np.all(np.abs(boxes[:-1, 1] - boxes[1:, 3] - 5 * 72 / 25.4) < 1.5)
fig.savefig(OUTPUT / "Figure-S1.pdf", dpi=600, metadata={"CreationDate": None})
fig.savefig(OUTPUT / "Figure-S1.svg", dpi=600, metadata={"Date": None})
fig.savefig(OUTPUT / "Figure-S1.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUTPUT / "Figure-S1.png", dpi=300)
plt.close(fig)

print("Figure S1 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
