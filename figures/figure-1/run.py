"""Reproduce Figure 1 from MICB and autosomal CpG placements."""
import csv
from collections import Counter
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
pc, gc = "#EFE8FA", "#DEEFEC"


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
    assert sorted(members) == list(range(-8, 10))
    stable = set.intersection(*members.values())
    assert len(stable) == 13 and len(members[-8]) == 15
    assert len(members[-8] - members[0]) == len(members[0] - members[-8]) == 2
    means = {k: mean(scores[c] for c in members[k]) for k in (0, -8)}
    assert [round(means[k], 2) for k in (0, -8)] == [6.97, 4.78]
    print(
        f"MICB: {len(changes)}/{len(shared)} placements changed. Graph {means[0]:.2f}%, −8 bp {means[-8]:.2f}%."
    )
    write("boundaries", boundaries)
    return changes, intervals


def windows():
    """Tally the 44 windows and compare three calls at each native CpG."""
    attempts = read("attempts")
    passed = {(r["chr"], r["stratum"], r["sample"]) for r in attempts if r["status"] == "ok"}
    assert len(attempts) == 264 and len(passed) == 188
    counts = Counter()
    seen = set()
    for r in read("native-cpg"):
        path = (r["chr"], r["stratum"], r["sample"])
        key = (*path, r["contig"], r["c0"])
        assert path in passed and key not in seen
        seen.add(key)
        calls = {r[k] for k in ("graph_ref_c0", "forward_ref_c0", "reversed_ref_c0")}
        if len(calls) > 1:
            counts["disagree"] += 1
            assert r["chr"] == "chr17" and r["stratum"] == "maximum"
        elif calls == {"NA"}:
            counts["unmapped"] += 1
        else:
            counts["concordant"] += 1
    assert counts == dict(concordant=2127, unmapped=47, disagree=12)
    write("concordance", [dict(native_cpgs=len(seen), **counts)])
    eligible = []
    for stratum in ["median", "maximum"]:
        for chrom in range(1, 23):
            group = [r for r in attempts if r["chr"] == f"chr{chrom}" and r["stratum"] == stratum]
            assert len(group) == len({r["sample"] for r in group}) == 6
            eligible.append(
                dict(
                    chr=f"chr{chrom}",
                    stratum=stratum,
                    attempts=len(group),
                    eligible=sum(r["status"] == "ok" for r in group),
                )
            )
    write("eligibility", eligible)
    return eligible, counts


def render():
    changes, intervals = micb()
    eligible, counts = windows()
    # Preserve original pixel arrays. The first viewport excludes only the toolbar and footer.
    tube = plt.imread(INPUT / "micb.png")
    check = plt.imread(INPUT / "micb-s-8-detail.png")
    assert tube.shape[:2] == (2410, 4435)
    top, stop = 385, 2160
    scale = 170 / tube.shape[1]
    h1 = scale * (stop - top)
    h3 = 170 * check.shape[0] / check.shape[1]
    fig, (a, b, c, d) = plate([h1, 40, h3, 29])
    a.imshow(
        tube,
        extent=(0, 175, (tube.shape[0] - top) * scale, -top * scale),
        origin="upper",
        interpolation="none",
        aspect="auto",
    )
    a.set_ylim(h1, 0)
    c.imshow(check, extent=(0, 175, h3, 0), origin="upper", interpolation="none", aspect="auto")
    c.set_ylim(h3, 0)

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

    d.set_ylim(34, 5)
    txt(d, 0, 9, "Branch count", 6.6, grey)
    txt(d, 175, 9, "Eligible", 6.6, grey, True, "right")
    for j, name in enumerate(["median", "maximum"]):
        y = 14 + j * 6.6
        txt(d, 0, y, name.capitalize(), 6.8, ink, True)
        count = 0
        for k in range(1, 23):
            xp = 25 + (k - 1) * 5.77
            (row,) = [r for r in eligible if r["chr"] == f"chr{k}" and r["stratum"] == name]
            m = row["eligible"]
            count += m
            if not j:
                txt(d, xp + 2.6, 9, k, 6.1, grey, False, "center")
            color = ["#E5EBEF", "#CCE2E0", "#AFD6D0", "#83C3BA", "#3C9389", "#207A71", green][m]
            bar(d, xp, y - 2.9, 5.2, 5.75, color)
            txt(d, xp + 2.6, y, m, 6.6, "white" if m > 3 else ink, True, "center")
        assert count == [130, 58][j]
        txt(d, 175, y, f"{count} / 132", 7, ink, True, "right")
    txt(d, 0, 27.2, "Autosome numbers above each column", 6.4, grey)
    txt(d, 175, 27.2, "Eligible haplotypes per window, out of six", 6.4, grey, False, "right")
    txt(d, 0, 32.1, f"{sum(counts.values()):,} native CpGs", 6.9, ink, True)
    txt(
        d,
        175,
        32.1,
        f"{counts['concordant']:,} same reference CpG     /     {counts['unmapped']} without a conserved pair     /     {counts['disagree']} placement-sensitive",
        6.6,
        ink,
        False,
        "right",
    )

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
    fig.savefig(OUTPUT / "Figure1.pdf", dpi=600)
    fig.savefig(OUTPUT / "Figure1.svg")
    fig.savefig(OUTPUT / "Figure1.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("Wrote Figure1 and source tables to", OUTPUT)


if __name__ == "__main__":
    main()
