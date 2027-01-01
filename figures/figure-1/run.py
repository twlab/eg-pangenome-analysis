"""Reproduce Figure 1 from MICB site assignments and the Table 12 observations."""
import csv
import sys
from statistics import mean
from pathlib import Path
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
INPUT = HERE / "input"
OUTPUT = HERE / "output"

# Recompute panel d from source paths and scores even when Table 12 has not been run.
sys.path.insert(0, str(HERE.parents[1] / "tables" / "table-12"))
from sensitivity import figure_inputs


def read(name):
    with (INPUT / f"{name}.tsv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(name, rows):
    with (OUTPUT / f"{name}.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "eg-micb",
        "axes.linewidth": 0.58,
        "savefig.facecolor": "white",
    }
)
ink, grey, pale, rule = "#142D42", "#435A70", "#EFF3F6", "#B5C7D2"
purple, ochre, green, blue = "#653598", "#A14813", "#006F67", "#165C99"


def txt(ax, x, y, label, sz=6.8, c=ink, b=False, h="left", **kw):
    ax.text(
        x,
        y,
        str(label),
        ha=h,
        va="center",
        fontsize=sz,
        color=c,
        fontweight="bold" if b else "normal",
        **kw,
    )


def bar(ax, x, y, w, h, col):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=col, edgecolor="none", zorder=0))


def line(ax, x, y, X, Y, col=rule, width=0.5, **kw):
    ax.plot([x, X], [y, Y], color=col, lw=width, solid_capstyle="butt", zorder=1, **kw)


def pt(ax, x, y, col, shape="o", size=3, opened=False):
    ax.plot(
        x,
        y,
        marker=shape,
        ms=size,
        mfc="white" if opened else col,
        mec=col,
        mew=0.58,
        linestyle="none",
        zorder=2,
    )


def plate(sizes):
    # The layout coordinates are millimetres. The left margin holds only panel letters.
    gap = 3.4
    height = sum(sizes) + gap * (len(sizes) - 1) + 6
    fig, axes = plt.subplots(
        len(sizes), 1, figsize=(183 / 25.4, height / 25.4), gridspec_kw={"height_ratios": sizes}
    )
    fig.subplots_adjust(
        left=9 / 183,
        right=179 / 183,
        top=1 - 3 / height,
        bottom=3 / height,
        hspace=gap / np.mean(sizes),
    )
    for ax, h, i in zip(axes, sizes, "abcd"):
        ax.set_xlim(0, 175)
        ax.set_ylim(h, 0)
        ax.set_axis_off()
        ax.text(
            -0.035,
            1,
            i,
            va="top",
            ha="left",
            fontsize=9.5,
            fontweight="bold",
            color=ink,
            transform=ax.transAxes,
        )
    return fig, axes


def micb():
    """Match each reference CpG to its native site under the two alignments."""
    sites = read("placement")
    assert len(sites) == 45 and {r["accession"] for r in sites} == {"CM089172.1"}
    scores = {int(r["native_C_1based"]): float(r["ONT_5mC_percent"]) for r in sites}
    assert len(scores) == len(sites) and all(0 <= v <= 100 for v in scores.values())
    graph = {
        int(r["graph_reference_C_or_pair"]): int(r["native_C_1based"])
        for r in sites
        if r["graph_context"] == "shared"
    }
    pairwise = {
        int(r["pairwise_reference_C_or_pair"]): int(r["native_C_1based"])
        for r in sites
        if r["pairwise_reference_bases"] == "CG"
    }
    shared = sorted(graph.keys() & pairwise.keys())
    changes = [
        dict(
            reference_C_1based=c,
            pairwise_native_C=pairwise[c],
            pairwise_ONT_5mC_percent=scores[pairwise[c]],
            graph_native_C=graph[c],
            graph_ONT_5mC_percent=scores[graph[c]],
        )
        for c in shared
        if pairwise[c] != graph[c]
    ]
    assert len(shared) == 29 and len(changes) == 4
    assert all(r["pairwise_native_C"] - r["graph_native_C"] == 178 for r in changes)
    write("changed", changes)

    # Both C and G must fit inside each one-based inclusive interval.
    def inside(first, last):
        return {c for c in scores if first <= c < last}

    (gap,) = [r for r in read("gaps") if r["kind"] == "between records"]
    start = int(gap["donor_after"]) + 1
    width = int(gap["missing_donor_bases"])
    intervals = [
        ("Pairwise gap", ochre, start, len(inside(start, start + width - 1)), int(gap["ref_after"]))
    ]
    boundaries = []
    members = {}
    for row in read("boundaries"):
        k = int(row["shift_bp"])
        lo, hi = int(row["first_Coord1"]), int(row["last_Coord1"])
        assert hi - lo + 1 == width == 178
        members[k] = inside(lo, hi)
        if k == 0:
            intervals.append(
                ("Minigraph–Cactus", purple, lo, len(members[k]), int(row["junction_GRCh38_after"]))
            )
        boundaries.append(
            dict(
                **row,
                CpGs=len(members[k]),
                mean_5mC_pct=mean(scores[c] for c in members[k]),
                CpG_C1_list=",".join(map(str, sorted(members[k]))),
            )
        )
    assert [r[3] for r in intervals] == [14, 15] and intervals[1][2] - start == 38
    assert len(boundaries) == len(members) == 18 and sorted(members) == list(range(-8, 10))
    assert all(int(r["first_Coord1"]) - int(r["shift_bp"]) == intervals[1][2] for r in boundaries)
    assert len(set.union(*members.values())) == 17
    stable = set.intersection(*members.values())
    assert len(stable) == 13 and len(members[-8]) == 15
    assert round(mean(scores[c] for c in stable), 2) == 5.51
    assert len(members[-8] - members[0]) == len(members[0] - members[-8]) == 2
    means = {k: mean(scores[c] for c in members[k]) for k in (0, -8)}
    assert [round(means[k], 2) for k in (0, -8)] == [6.97, 4.78]
    print(
        f"MICB: {len(changes)}/{len(shared)} placements changed. Graph {means[0]:.2f}%, −8 bp {means[-8]:.2f}%."
    )
    write("boundaries", boundaries)
    exchange = [
        dict(action=action, native_C_1based=c, ONT_5mC_percent=scores[c])
        for action, removed_from, kept_in in [("enter", 0, -8), ("leave", -8, 0)]
        for c in sorted(members[kept_in] - members[removed_from])
    ]
    assert [r["native_C_1based"] for r in exchange] == [31450339, 31450343, 31450517, 31450521]
    assert [round(r["ONT_5mC_percent"], 2) for r in exchange] == [0, 0, 15.62, 17.24]
    assert (
        abs(
            sum(r["ONT_5mC_percent"] * (1 if r["action"] == "enter" else -1) for r in exchange) / 15
            - (means[-8] - means[0])
        )
        < 1e-10
    )
    write("exchanged", exchange)
    return changes, intervals, exchange


def sensitivity():
    """Check the pooled results against all 88 selected loci in each range."""
    ranges, by_locus = figure_inputs()
    index = {(r["scope"], r["metric"]): r for r in ranges}
    assert len(index) == len(ranges) == 20
    cells = {(r["scope"], r["locus"]): r for r in by_locus}
    assert len(cells) == len(by_locus) == 176
    loci = {r["locus"] for r in by_locus}
    assert len(loci) == 88
    metrics = ("any_ge1", "equal_ge1", "anchored_ge1")
    scopes = ("all", "within_8")
    for locus in loci:
        full, nearby = (cells[s, locus] for s in scopes)
        assert all(full[key] == nearby[key] for key in ("all", "complete"))
        assert all(int(full[key]) >= int(nearby[key]) for key in metrics)
        for r in (full, nearby):
            assert int(r["all"]) >= int(r["complete"]) > 0
            assert (
                int(r["complete"])
                >= int(r["any_ge1"])
                >= int(r["equal_ge1"])
                >= int(r["anchored_ge1"])
                >= 0
            )
            assert int(r["complete_swap"]) >= int(r["equal_ge1"])
    data = {}
    for scope in scopes:
        group = [cells[scope, l] for l in loci]
        total = sum(int(r["all"]) for r in group)
        complete = sum(int(r["complete"]) for r in group)
        assert (total, complete) == (3980, 3833)
        for m in metrics:
            row = index[scope, m]
            num = sum(int(r[m]) for r in group)
            assert num == int(row["n"]) and sum(int(r[m]) > 0 for r in group) == int(
                row["positive_loci"]
            )
            assert int(row["denominator"]) == complete and int(row["eligible_loci"]) == len(loci)
            percent = 100 * num / complete
            assert abs(percent - float(row["pooled_pct"])) <= 0.0005
            data[scope, m] = dict(
                scope=scope,
                metric=m,
                n=num,
                complete=complete,
                percent=percent,
                loci=int(row["positive_loci"]),
            )
    assert [d["n"] for d in data.values()] == [1136, 1024, 866, 638, 471, 320]
    write("sensitivity", list(data.values()))
    return data


def annotate_sites(c, exchange):
    # Vector callouts above the highlighted marks in the unmodified browser capture.
    # Targets are the marker centers in the 4615 x 1320 original, measured in pixels.
    marks = [(231, 837), (321, 837), (4215.5, 762), (4305, 754)]
    for i, (action, x, title) in enumerate(
        [("enter", 22, "Two CpGs enter"), ("leave", 152, "Two CpGs leave")]
    ):
        sites = exchange[2 * i : 2 * i + 2]
        assert all(site["action"] == action for site in sites)
        numbers = [f"{r['ONT_5mC_percent']:.2f}%" for r in sites]
        h = "left" if i == 0 else "right"
        txt(c, x, 16.2, title, 7.3, ink, True, h, zorder=4)
        txt(c, x, 19.4, " and ".join(numbers), 7, ink, False, h, zorder=4)
        for j, (px, py) in enumerate(marks[2 * i : 2 * i + 2]):
            xx = px * 175 / 4615
            yy = py * 170 / 4615
            start = x + (-1.4 if i == 0 else 1.4)
            corner = 20.3 if i == 0 else 153.7
            c.plot(
                [start, corner, xx, xx],
                [
                    17 + 1.8 * (j if i == 0 else 1 - j),
                    17 + 1.8 * (j if i == 0 else 1 - j),
                    yy - 4.2,
                    yy - 1.5,
                ],
                color=ink,
                lw=0.62,
                solid_capstyle="butt",
                zorder=3,
            )


def compare(d):
    # All comparisons use a common set of complete donor-locus observations.
    vals = sensitivity()
    total = vals["all", "any_ge1"]["complete"]
    d.set_ylim(31, 0)
    txt(d, 0, 2.6, "Placements compared", 7.2, ink, True)
    txt(d, 0, 6.7, f"{total:,} donor–locus observations", 6.6, grey)
    txt(d, 87.5, 2.6, "Change in mean 5mC ≥1 percentage point", 7.1, ink, True, "center")
    heads = [
        ("all", "Full range", green, "o", False),
        ("within_8", "Within ±8 bp", grey, "s", True),
    ]
    for pos, (_, label, col, shape, opened) in zip((71, 102), heads):
        pt(d, pos - 9.8, 6.75, col, shape, size=4.2, opened=opened)
        txt(d, pos - 7.6, 6.75, label, 6.8, col, True)

    def xp(x):
        return 124 + x * 1.6

    for x in range(0, 31, 10):
        txt(d, xp(x), 6.75, f"{x}%", 6.4, grey, False, "center")
        line(d, xp(x), 9, xp(x), 30, rule, 0.4)
    line(d, 0, 9, 175, 9)
    line(d, 0, 30, 175, 30)
    bar(d, 0, 23.1, 175, 6.9, "#E7F3F1")
    for j, (metric, label) in enumerate(
        [
            ("any_ge1", "Any two placements"),
            ("equal_ge1", "Any two with equal CpG counts"),
            ("anchored_ge1", "Graph vs. alternative with equal count"),
        ]
    ):
        y = 12.5 + j * 7
        key = j == 2
        txt(d, 0.9, y, label, 7.0, ink, key)
        line(
            d,
            xp(vals["within_8", metric]["percent"]),
            y,
            xp(vals["all", metric]["percent"]),
            y,
            green if key else grey,
            0.85 if key else 0.6,
        )
        for pos, (scope, _, col, shape, opened) in zip((71, 102), heads):
            rec = vals[scope, metric]
            pct = rec["percent"]
            txt(d, pos, y, f"{rec['n']:,}  ({pct:.1f}%)", 7.2, col, key, "center")
            pt(d, xp(pct), y, col, shape, size=4.8 if key else 4.1, opened=opened)


def render():
    changes, intervals, exchange = micb()
    # Preserve original pixel arrays. The first viewport excludes only the toolbar and footer.
    tube = plt.imread(INPUT / "micb.png")
    check = plt.imread(INPUT / "micb-s-8-detail.png")
    assert tube.shape[:2] == (2410, 4435)
    top, stop = 385, 2160
    scale = 170 / tube.shape[1]
    h1 = scale * (stop - top)
    h3 = 170 * check.shape[0] / check.shape[1]
    fig, (a, b, c, d) = plate([h1, 40, h3, 31])
    a.imshow(
        tube,
        extent=(0, 175, (tube.shape[0] - top) * scale, -top * scale),
        origin="upper",
        interpolation="none",
        aspect="auto",
    )
    a.set_ylim(h1, 0)
    assert check.shape[:2] == (1320, 4615)
    c.imshow(check, extent=(0, 175, h3, 0), origin="upper", interpolation="none", aspect="auto")
    c.set_ylim(h3, 0)
    annotate_sites(c, exchange)

    # Compare the two actual alignments. These coordinates differ from the shift in c.
    b.set_ylim(44, 4)
    for y, (name, clr, lo, n, anchor) in zip([9, 14.5], intervals):
        left = 39 + (lo - intervals[0][2]) * 0.33
        txt(b, 0, y, name, 6.8, clr, True)
        bar(b, left, y - 2, 178 * 0.33, 4, clr)
        txt(b, left + 89 * 0.33, y, f"{lo:,}–{lo+177:,}", 6.5, "white", True, "center")
        txt(b, 115, y, f"{n} CpGs", 6.5, clr, True)
        txt(b, 174, y, f"After chr6:{anchor:,}", 6.4, grey, False, "right")
    for pos, label, color in [
        (0, "GRCh38 C", ink),
        (25, "Pairwise C", ochre),
        (50, "Graph C", purple),
        (73, "Pairwise 5mC", ochre),
        (96, "Graph 5mC", purple),
    ]:
        txt(b, pos, 21, label, 6.5, color, True)
    xb = lambda v: 125 + v * 2.26
    for value in range(0, 21, 5):
        txt(b, xb(value), 21, str(value), 6.4, grey, False, "center")
        line(b, xb(value), 23, xb(value), 43, rule, 0.4)
    txt(b, 175, 21, "%", 6.3, grey, False, "right")
    line(b, 0, 23, 175, 23)
    for r, rec in enumerate(changes):
        y = 25.5 + r * 5
        if r % 2 == 0:
            bar(b, 0, y - 2.4, 114, 4.8, pale)
        for pos, key in [
            (0, "reference_C_1based"),
            (25, "pairwise_native_C"),
            (50, "graph_native_C"),
        ]:
            txt(b, pos, y, f"{int(rec[key]):,}", 6.7)
        pv, gv = float(rec["pairwise_ONT_5mC_percent"]), float(rec["graph_ONT_5mC_percent"])
        txt(b, 89, y, f"{pv:.2f}%", 6.7, ochre, True, "right")
        txt(b, 110, y, f"{gv:.2f}%", 6.7, purple, True, "right")
        line(b, xb(pv), y, xb(gv), y, grey, 0.7)
        pt(b, xb(pv), y, ochre, size=3.5)
        pt(b, xb(gv), y, purple, "s", 3.1)
    line(b, 0, 43, 175, 43)

    compare(d)
    fig.canvas.draw()
    # Each panel shares both horizontal edges. Measure the discrepancy in points.
    edges = np.array([(ax.get_position().x0, ax.get_position().x1) for ax in fig.axes])
    assert np.ptp(edges, axis=0).max() * fig.get_figwidth() * 72 <= 1.5
    return fig


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable the data checks.")
    OUTPUT.mkdir(exist_ok=True)
    fig = render()
    fig.savefig(OUTPUT / "Figure1.png", dpi=300)
    fig.savefig(OUTPUT / "Figure1.pdf", dpi=600, metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(OUTPUT / "Figure1.svg", metadata={"Date": None})
    fig.savefig(OUTPUT / "Figure1.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("Wrote Figure1 and source tables to", OUTPUT)


if __name__ == "__main__":
    main()
