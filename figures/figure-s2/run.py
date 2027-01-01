"""Render Supplementary Figure S2 from its source tables."""
from pathlib import Path
import csv
import math
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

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
        "svg.hashsalt": "eg3-fiber-s2",
        "axes.linewidth": 0.6,
        "savefig.facecolor": "white",
    }
)
ink, grey, pale, rule = "#142D42", "#455F76", "#F2F6F8", "#B9C9D5"
purple, ochre, green, blue = "#653598", "#A14813", "#006F67", "#165C99"
missing = "#8999AB"
meth = LinearSegmentedColormap.from_list(
    "5mC", ["#F4F6F8", "#CAECE2", "#80C9BB", "#3FA294", "#1A7678", "#17436C", "#172443"]
)
fiber = LinearSegmentedColormap.from_list(
    "accessible",
    ["#FFFAED", "#F9D59C", "#E99947", "#C46124", "#993B19", "#64251E", "#3B141B"],
)


def rows(label):
    with (INPUT / f"Source-S2{label}.tsv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def text(ax, x, y, s, size=6.6, col=ink, bold=False, align="left"):
    ax.text(
        x,
        y,
        str(s),
        ha=align,
        va="center",
        fontsize=size,
        color=col,
        fontweight="bold" if bold else "normal",
    )


def line(ax, x0, y0, x1, y1, col=rule, lw=0.5):
    ax.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="butt", zorder=1)


def box(ax, x, y, w, h, fill, edge="none", lw=0.4):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, lw=lw))


def point(ax, x, y, col, marker="o", size=3.6, empty=False):
    ax.plot(
        x,
        y,
        marker=marker,
        ms=size,
        mfc="white" if empty else col,
        mec=col,
        mew=0.72,
        linestyle="none",
        zorder=3,
    )


def panel(ax, letter):
    text(ax, 0, 2, letter, 9, ink, True)


def scale(ax, left, width, y, palette, ticks):
    for i in range(128):
        box(
            ax,
            left + i * width / 128,
            y,
            width / 128 * (1.65 if i < 127 else 1),
            2.5,
            palette(i / 127),
        )
    box(ax, left, y, width, 2.5, "none", rule, 0.3)
    for v in ticks:
        xx = left + width * math.sqrt(v / ticks[-1])
        text(ax, xx, y + 5.2, v, 6.15, grey, False, "center")


A, B, hits, C = [rows(t) for t in ("a", "b", "b-Fiber", "c")]
# The native Fiber-seq percentages apply to intervals of different lengths.
assert len(hits) == 361 and len({r["path"] for r in B}) == 16
for record in B:
    for platform in ("ONT", "PacBio"):
        blocks = [
            h for h in hits if h["platform"] == platform and h["path"] == record["path"]
        ]
        if record[platform + "_status"] == "unlisted":
            assert not blocks
            continue
        weights = [int(h["last_bp"]) - int(h["first_bp"]) + 1 for h in blocks]
        assert sum(weights) == int(record[platform + "_covered_bp"])
        weighted = np.average(
            [float(h["accessible_percent"]) for h in blocks], weights=weights
        )
        assert np.isclose(weighted, float(record[platform + "_mean"]))
assert [sum(int(r["nonzero_means"]) == n for r in C) for n in range(3)] == [42, 35, 12]
sizes = [44, 79, 41]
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
for ax, height in zip(fig.axes, sizes):
    ax.set_xlim(0, 175)
    ax.set_ylim(height, 0)
    ax.set_axis_off()

# a. Raw steps span the exact clipped bases. CpGs mark cytosine centers.
path = next(r for r in B if r["path"] == "HG00438#1")
assert (path["contig"], int(path["start0"]), int(path["end0"])) == (
    "CM089172.1",
    31450346,
    31450524,
)
assert path["bp"] == "178" and path["ONT_covered_bp"] == "178"
panel(a, "a")
text(
    a,
    175,
    2,
    "HG00438#1   /   CM089172.1   /   31,450,347–31,450,524",
    6.55,
    grey,
    False,
    "right",
)


def x(i):
    return 29 + i * 144 / 178


for i, j, col, cap in [
    (0, 25, purple, "TAA + 22 Ts"),
    (25, 178, green, "Shared 153 bp segment   ·   15 CpGs"),
]:
    text(a, (x(i) + x(j)) / 2, 7.5, cap, 6.35, col, True, "center")
    line(a, x(i), 10, x(j), 10, col, 1.35)
for origin, heading, col in [(23.3, "Fiber-seq", ochre), (37.3, "5mC", green)]:
    text(a, 0, origin - 6.5, "ONT " + heading, 6.7, col, True)
    text(
        a,
        0,
        origin - 2.4,
        "Accessible (%)" if heading == "Fiber-seq" else "Methylated (%)",
        6.3,
        grey,
    )
    for level in (0, 10, 20):
        y = origin - 0.5 * level
        line(a, x(0), y, x(178), y, rule if level else grey, 0.36 if level else 0.54)
        text(a, 27.1, y, level, 6.15, grey, False, "right")
steps = [r for r in A if r["series"] == "Fiber-seq"]
assert int(steps[0]["first_bp"]) == 1 and int(steps[-1]["last_bp"]) == 178
assert all(
    int(r["last_bp"]) + 1 == int(s["first_bp"]) for r, s in zip(steps, steps[1:])
)
edges = [x(0)] + [x(int(r["last_bp"])) for r in steps]
values = np.array([float(r["percent"]) for r in steps])
assert np.all((values >= 0) & (values <= 20))
a.stairs(
    23.3 - 0.5 * values,
    edges,
    baseline=23.3,
    fill=True,
    facecolor="#FCECD8",
    edgecolor="none",
)
a.stairs(23.3 - 0.5 * values, edges, baseline=None, color=ochre, lw=1.05)
for r in A:
    if r["series"] == "5mC":
        i, j, v = int(r["first_bp"]), int(r["last_bp"]), float(r["percent"])
        assert 1 <= i == j <= 178 and 0 <= v <= 20
        xpos = x(i - 0.5)
        line(a, xpos, 37.3, xpos, 37.3 - 0.5 * v, green, 0.68)
        point(a, xpos, 37.3 - 0.5 * v, green, size=3.4)
for i in (1, 25, 50, 75, 100, 125, 150, 178):
    text(a, x(i - 0.5), 41.7, i, 6.2, grey, False, "center")
text(a, 0, 41.7, "Insertion base", 6.45, grey)

# b. The CpG matrix applies a square-root color scale to 5mC percentages from 0 to 65.
# Align the end of every interval to preserve both length and shared-segment position.
sites = [k for k in B[0] if k.isdigit()]
assert len(B) == 16 and len(sites) == 15 and sum(row["bp"] == "178" for row in B) == 6
assert len({r["path"].split("#")[0] for r in B}) == 15
platforms = [("ONT", 81), ("PacBio", 118)]
max_bp = max(int(r["bp"]) for r in B)
width = 33 / max_bp
panel(b, "b")
text(b, 175, 2, "16 of 97 insertion paths   /   15 samples", 6.55, grey, False, "right")
text(b, 0, 8.2, "Haplotype", 6.5, grey, True)
text(b, 23.4, 8.2, "bp", 6.5, grey, True, "right")
text(b, 51.5, 8.2, "ONT 5mC at shared CpGs (%)", 6.55, green, True, "center")
for platform, left in platforms:
    text(
        b,
        left + 16.5,
        8.2,
        platform + " accessibility (%)",
        6.55,
        ochre,
        True,
        "center",
    )
text(b, 165, 6.8, "Kinnex (bp)", 6.55, purple, True, "center")
text(b, 160, 9.8, "+", 6.65, purple, True, "center")
text(b, 170, 9.8, "−", 6.65, purple, True, "center")
for k, r in enumerate(B):
    cy = 13.2 + k * 3.5
    if k and r["bp"] != B[k - 1]["bp"]:
        line(b, 0, cy - 1.75, 24, cy - 1.75, rule, 0.4)
    text(b, 0, cy, r["path"], 6.25, ink, r["path"] == path["path"])
    text(b, 23.4, cy, r["bp"], 6.2, grey, False, "right")
    for strand, mid in [("plus", 160), ("minus", 170)]:
        raw = r[strand + "_covered_bp"]
        absent = r[strand + "_status"] == "unlisted"
        assert absent == (raw == "")
        if raw and int(raw) > 0:
            box(b, mid - 4.8, cy - 1.51, 9.6, 3.02, "#F1E9FA")
        text(
            b,
            mid,
            cy,
            "—" if absent else raw,
            6.2,
            purple if raw and int(raw) > 0 else grey,
            False,
            "center",
        )
    for j, site in enumerate(sites):
        v = r[site]
        assert v == "" or 0 <= float(v) <= 65
        fill = missing if v == "" else meth(math.sqrt(float(v) / 65))
        box(b, 26 + j * 3.4, cy - 1.51, 3.3, 3.02, fill)
    for platform, left in platforms:
        lead = left + 33 - int(r["bp"]) * width
        if r[platform + "_status"] == "unlisted":
            text(b, left + 16.5, cy, "—", 6.3, grey, False, "center")
            continue
        assert r[platform + "_status"] == "ok"
        box(b, lead, cy - 1.51, left + 33 - lead, 3.02, missing)
        blocks = []
        for h in hits:
            if (h["path"], h["platform"]) != (r["path"], platform):
                continue
            i, j, v = (
                int(h["first_bp"]),
                int(h["last_bp"]),
                float(h["accessible_percent"]),
            )
            assert 1 <= i <= j <= int(r["bp"]) and 0 <= v <= 100
            if blocks and blocks[-1][1] == i - 1 and blocks[-1][2] == v:
                blocks[-1][1] = j
            else:
                blocks.append([i, j, v])
        for i, j, v in blocks:
            box(
                b,
                lead + (i - 1) * width,
                cy - 1.51,
                (j - i + 1) * width,
                3.02,
                fiber(math.sqrt(v / 100)),
            )
        box(b, lead, cy - 1.51, left + 33 - lead, 3.02, "none", rule, 0.25)
box(b, 0, 70.9, 3, 2.3, missing)
text(b, 4, 72, "No record", 6.25, grey)
text(b, 1.5, 76.2, "—", 6.4, grey, False, "center")
text(b, 4, 76.2, "No track", 6.25, grey)
scale(b, 26, 51, 70.8, meth, [0, 5, 15, 30, 45, 65])
scale(b, 81, 43, 70.8, fiber, [0, 5, 15, 30, 60, 100])
text(b, 130, 72, "Kinnex values count bases with", 6.3, grey)
text(b, 130, 76.2, "a record on each strand.", 6.3, grey)

# c. Paired differences preserve individual observations, including ties at zero.
panel(c, "c")
assert len(C) == 89 and len({r["locus"] for r in C}) == 48
for r in C:
    means = [float(r[t + "_mean"]) for t in ("ONT", "PacBio")]
    assert np.isclose(means[0] - means[1], float(r["difference_pp"]))
    assert int(r["nonzero_means"]) == sum(v > 0 for v in means)
styles = [(grey, "o", 3.1, True), (blue, "D", 2.65, False), (ochre, "s", 2.9, False)]
for (pos, label), style in zip(
    [(100, "Both zero"), (123, "One positive"), (151, "Both positive")], styles
):
    point(c, pos, 2, *style)
    text(c, pos + 2.4, 2, label, 6.4, style[0], True)


def yy(value):
    assert -22 <= value <= 12
    return 20.8 - 0.69 * value


for left, panel in [(8, "initial"), (97, "additional")]:
    pairs = [t for t in C if t["panel"] == panel]
    n = len(pairs)
    assert n and [int(t["rank"]) for t in pairs] == list(range(1, n + 1))
    count = sum(t["nonzero_means"] == "0" for t in pairs)
    nloci = len({r["locus"] for r in pairs})
    text(c, left, 8.1, panel.capitalize() + f" set   ·   {nloci} loci", 6.65, ink, True)
    text(
        c,
        left + 77,
        8.1,
        f"{n} pairs   ·   {count} both zero",
        6.45,
        grey,
        False,
        "right",
    )
    for i in (-20, -10, 0, 10):
        y = yy(i)
        line(c, left, y, left + 77, y, rule if i else grey, 0.43 if i else 0.68)
        text(c, left - 1.8, y, str(i).replace("-", "−"), 6.2, grey, False, "right")
    for j, t in enumerate(pairs):
        yy0 = yy(float(t["difference_pp"]))
        point(c, left + 77 * (j + 0.5) / n, yy0, *styles[int(t["nonzero_means"])])
text(c, 0, 39.2, "Mean accessibility, ONT − PacBio (percentage points)", 6.45, grey)
text(
    c,
    175,
    39.2,
    "Paired intervals ordered by signed difference",
    6.45,
    grey,
    False,
    "right",
)

fig.canvas.draw()
bounds = np.array([ax.get_window_extent().extents for ax in fig.axes]) * 72 / fig.dpi
assert bounds.shape == (3, 4) and np.max(np.ptp(bounds[:, [0, 2]], axis=0)) < 1.5
assert np.all(np.abs(bounds[:-1, 1] - bounds[1:, 3] - 5 * 72 / 25.4) < 1.5)
fig.savefig(OUTPUT / "Figure-S2.pdf", dpi=600, metadata={"CreationDate": None})
fig.savefig(OUTPUT / "Figure-S2.svg", dpi=600, metadata={"Date": None})
fig.savefig(OUTPUT / "Figure-S2.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUTPUT / "Figure-S2.png", dpi=300)
plt.close(fig)

print("Figure S2 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
