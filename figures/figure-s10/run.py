"""Reproduce Supplementary Figure S10 from 44 autosomal alignment windows."""
import csv
from collections import Counter
from pathlib import Path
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
ink, grey, green = "#142D42", "#435A70", "#006F67"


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


def windows():
    """Tally the 44 windows and compare three calls at each native CpG."""
    attempts = read("attempts")
    passed = {(r["chr"], r["stratum"], r["sample"]) for r in attempts if r["status"] == "ok"}
    assert len(attempts) == 264 and len(passed) == 188
    excluded = Counter((r["stratum"], r["status"]) for r in attempts if r["status"] != "ok")
    assert excluded == {
        ("median", "missing_endpoint"): 2,
        ("maximum", "missing_endpoint"): 8,
        ("maximum", "absent"): 26,
        ("maximum", "multiple_fragments"): 25,
        ("maximum", "reversed_endpoint"): 15,
    }
    counts = Counter()
    disagreements = []
    seen = set()
    for r in read("native-cpg"):
        path = (r["chr"], r["stratum"], r["sample"])
        key = (*path, r["contig"], r["c0"])
        assert path in passed and key not in seen
        seen.add(key)
        calls = {r[k] for k in ("graph_ref_c0", "forward_ref_c0", "reversed_ref_c0")}
        if len(calls) > 1:
            disagreements.append(r)
            counts["disagree"] += 1
            assert r["chr"] == "chr17" and r["stratum"] == "maximum"
        elif calls == {"NA"}:
            counts["unmapped"] += 1
        else:
            counts["concordant"] += 1
    assert counts == dict(concordant=2127, unmapped=47, disagree=12)
    assert Counter(r["sample"] for r in disagreements) == {"HG01496#1": 6, "NA18522#1": 6}
    assert all(r["forward_ref_c0"] != r["reversed_ref_c0"] for r in disagreements)
    assert sum(r["graph_ref_c0"] == r["forward_ref_c0"] for r in disagreements) == 8
    assert sum(r["graph_ref_c0"] == r["reversed_ref_c0"] for r in disagreements) == 4
    write("disagreements", disagreements)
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


def grid():
    eligible, counts = windows()
    fig, d = plt.subplots(figsize=(176 / 25.4, 35 / 25.4))
    fig.subplots_adjust(left=3 / 176, right=173 / 176, bottom=3 / 35, top=32 / 35)
    d.set_axis_off()
    d.set_xlim(0, 175)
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

    return fig


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable the data checks.")
    OUTPUT.mkdir(exist_ok=True)
    fig = grid()
    fig.savefig(OUTPUT / "Figure-S10.png", dpi=300)
    fig.savefig(OUTPUT / "Figure-S10.pdf", dpi=600, metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(OUTPUT / "Figure-S10.svg", metadata={"Date": None})
    fig.savefig(OUTPUT / "Figure-S10.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("Wrote Figure-S10 and source tables to", OUTPUT)


if __name__ == "__main__":
    main()
