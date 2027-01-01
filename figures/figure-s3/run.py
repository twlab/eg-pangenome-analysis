"""Recreate Supplementary Figure S3 from the per-haplotype Kinnex measurements, using Python."""
import csv
from pathlib import Path
from collections import Counter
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
        "svg.hashsalt": "micb-rna-edges",
        "axes.linewidth": 0.6,
        "savefig.facecolor": "white",
    }
)
ink, grey, rule = "#142D42", "#435C73", "#C0CFD9"
blue, green, pale, light, orange = "#165C99", "#007367", "#E0F2EF", "#F0F4F8", "#FBE8C9"

with (INPUT / "rna.tsv").open(encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
rna = [r for r in rows if r["specific_minus_id"]]
hits = [r for r in rna if int(r["specific_minus_overlap_bp"]) > 0]
inside = [r for r in hits if int(r["specific_minus_first0"]) >= int(r["start0"])]
assert [len(z) for z in (rows, rna, hits, inside)] == [97, 85, 57, 53]
assert all(int(r["specific_minus_shared_bp"]) == 153 for r in hits)
assert all(
    int(r["specific_minus_from_insertion"])
    == int(r["bp"]) - 153 + int(r["specific_minus_from_shared"])
    for r in hits
)
assert all(-4 <= int(r["specific_minus_from_shared"]) <= 0 for r in inside)
assert all(r["combined_minus_first0"] == r["specific_minus_first0"] for r in hits)
sets = ["specific", "combined"]
edges = [
    Counter(
        int(r[t + "_minus_from_shared"])
        for r in rna
        if int(r[t + "_minus_overlap_bp"]) > 0
    )
    for t in sets
]
buckets = sorted(edges[0].keys() | edges[1].keys())
assert [sum(z.values()) for z in edges] == [57, 65] and len(buckets) == 10
assert sum(bool(int(r["specific_plus_overlap_bp"])) for r in rna) == 10
assert (
    sum(
        bool(int(r["specific_plus_overlap_bp"]) or int(r["specific_minus_overlap_bp"]))
        for r in rna
    )
    == 60
)
assert len({int(r["bp"]) for r in rows}) == 8
assert all(bool(r["specific_plus_id"]) == bool(r["specific_minus_id"]) for r in rows)
assert len({r["path"].split("#")[0] for r in inside}) == 52
for r in hits:
    assert int(r["specific_minus_first0"]) - int(r["start0"]) == int(
        r["specific_minus_from_insertion"]
    )
W, H = 183, 182
sizes = [31, 93, 40]
fig, (a, b, c) = plt.subplots(
    3, 1, figsize=(183 / 25.4, 182 / 25.4), gridspec_kw={"height_ratios": sizes}
)
fig.subplots_adjust(
    left=4 / W, right=179 / W, top=1 - 4 / H, bottom=4 / H, hspace=5 / np.mean(sizes)
)
for ax, height in zip(fig.axes, sizes):
    ax.set(xlim=(0, 175), ylim=(height, 0))
    ax.axis("off")


def label(ax, x, y, s, pt=6.6, col=ink, weight="normal", align="left"):
    ax.text(
        x, y, str(s), fontsize=pt, ha=align, va="center", color=col, fontweight=weight
    )


def panel(ax, letter):
    label(ax, 0, 2, letter, 9, ink, "bold")


def rect(ax, x, y, w, h, fill):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor="none"))


def line(ax, x, y, x1, y1, color=rule, lw=0.55):
    ax.plot([x, x1], [y, y1], color=color, lw=lw, solid_capstyle="butt")


def num(t):
    return str(t).replace("-", "−")


panel(a, "a")
for i, (key, n, counts) in enumerate(
    [
        (
            "Insertion paths",
            97,
            [("Both strands listed", 85, blue), ("Unlisted", 12, light)],
        ),
        (
            "Minus strand",
            85,
            [("Overlapping record", 57, green), ("No overlap", 28, light)],
        ),
        ("Plus strand", 85, [("Overlap", 10, green), ("No overlap", 75, light)]),
    ]
):
    y = 7 + i * 8.6
    label(a, 0, y + 3.15, key, 6.6, ink, "bold")
    left = 31
    for text, value, color in counts:
        width = 143 * value / n
        rect(a, left, y, width, 6.3, color)
        label(
            a,
            left + width / 2,
            y + 3.15,
            f"{text}  {value}",
            6.3,
            ink if color == light else "white",
            "bold",
            "center",
        )
        left += width
panel(b, "b")
label(b, 0, 9, "Length", 6.6, ink, "bold")
label(b, 14, 9, "Inside / all¹", 6.6, ink, "bold")
label(b, 34, 9, "From the first inserted base", 6.8, ink, "bold")
label(b, 109, 9, "From the first base of the shared node", 6.8, ink, "bold")
for x, color, s in [(34, orange, "Thymine run"), (66, pale, "Shared node")]:
    rect(b, x, 13, 5, 2.8, color)
    label(b, x + 6.3, 14.35, s, 6.5, grey)
b.plot(110.5, 14.35, "o", ms=2.7, color=ink)
label(b, 114, 14.35, "One path per dot", 6.45, grey)
for j, bp in enumerate(sorted({int(r["bp"]) for r in rows})):
    y = 21.1 + j * 7.65
    g = [r for r in hits if int(r["bp"]) == bp]
    selected = [r for r in inside if int(r["bp"]) == bp]
    label(b, 0, y, str(bp) + " bp", 6.6, ink, "bold")
    label(b, 21, y, f"{len(selected)} / {len(g)}", 6.6, grey, "normal", "center")
    for x, lo, key, edge in [
        (34, 14, "specific_minus_from_insertion", bp - 153),
        (109, -15, "specific_minus_from_shared", 0),
    ]:
        loc = x + 2.15 * (edge - lo)
        rect(b, x, y - 3.48, loc - x, 6.96, orange)
        rect(b, loc, y - 3.48, x + 64.5 - loc, 6.96, pale)
        line(b, loc, y - 3.48, loc, y + 3.48, green, 0.66)
        counts = Counter(int(r[key]) for r in selected)
        for v, m in counts.items():
            assert lo < v < lo + 30 and m <= 7
            b.scatter(
                np.full(m, x + 2.15 * (v - lo)),
                y + 0.965 * (np.arange(m) - (m - 1) / 2),
                s=5.05,
                c=ink,
                edgecolors="none",
                zorder=4,
            )
for start, lo in [(34, 14), (109, -15)]:
    line(b, start, 78.9, start + 64.5, 78.9, grey)
    for v in range(15 if lo > 0 else -15, lo + 31, 5):
        x = start + 2.15 * (v - lo)
        line(b, x, 78.9, x, 79.9, grey)
        label(b, x, 82, num(v), 6.4, grey, "normal", "center")
    label(b, start + 32.25, 86, "Offset (bp)", 6.55, ink, "normal", "center")
label(
    b,
    0,
    91.2,
    "¹ Inside / all minus-strand overlaps across eight insertion lengths. Of 57 paths, 53 have an edge inside and four before the insertion.",
    6.35,
    grey,
)

panel(c, "c")
label(c, 0, 10, "Offset (bp)", 6.6, ink, "bold")
for i, (title_, n, color) in enumerate(
    [("Specific", 57, blue), ("Combined", 65, green)]
):
    label(c, 0, 18 + i * 9, title_, 6.7, color, "bold")
    label(c, 24, 18 + i * 9, f"n = {n}", 6.5, grey, "normal", "right")
    top = 14.4 + i * 9
    for j, v in enumerate(buckets):
        left = 27 + 14.8 * j
        if i == 0:
            label(c, left + 7, 10, num(v), 6.6, ink, "bold", "center")
        count = edges[i][v]
        rect(c, left, top, 14, 7.2, light)
        if count:
            rect(c, left + 1.3, top + 5.8, 11.4 * count / 16, 0.84, color)
        label(c, left + 7, top + 3.1, count, 6.9, color, "bold", "center")
label(
    c,
    0,
    36,
    "Offsets from the shared node are categorical. Combined tracks retain the same lower edge on all 57 paths and add eight overlaps.",
    6.45,
    grey,
)
fig.canvas.draw()
bounds = np.array([ax.get_window_extent().extents for ax in fig.axes]) * 72 / fig.dpi
assert max(np.ptp(bounds[:, [0, 2]], axis=0)) < 1.5
assert np.all(abs(bounds[:-1, 1] - bounds[1:, 3] - 5 * 72 / 25.4) < 1.5)
fig.savefig(OUTPUT / "Figure-S3.pdf", dpi=600, metadata={"CreationDate": None})
fig.savefig(OUTPUT / "Figure-S3.svg", dpi=600, metadata={"Date": None})
fig.savefig(OUTPUT / "Figure-S3.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUTPUT / "Figure-S3.png", dpi=300)
plt.close(fig)

print("Figure S3 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
