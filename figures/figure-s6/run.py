"""Recreate Figure S6 after verifying 8,118 graph-matched values across 99 SVA haplotypes."""
from statistics import mean
from pathlib import Path
import csv
import runpy
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "input"
OUTPUT = ROOT / "output"
if not __debug__:
    raise RuntimeError("Run without Python optimization so data checks remain active.")
OUTPUT.mkdir(exist_ok=True)
runpy.run_path(str(ROOT / "verify.py"), run_name="__main__")


def rows(f):
    with (INPUT / f).open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


navy = "#15314A"
grey = "#415D70"
blue = "#155E9A"
rust = "#BC5015"
teal = "#00756A"
pale = "#DCE6EC"
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "TE-20B",
        "font.size": 7,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.edgecolor": grey,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": grey,
        "ytick.color": grey,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "legend.frameon": False,
        "savefig.facecolor": "white",
    }
)


def letter(ax, i, x, dy):
    ax.text(
        x,
        dy,
        i,
        fontsize=9,
        weight="bold",
        va="bottom",
        ha="left",
        transform=ax.transAxes,
    )


def save(fig, name, ids):
    fig.canvas.draw()
    # The panels have the same left and right edges and equal vertical spacing.
    bounds = (
        np.array([ax.get_window_extent().extents for ax in fig.axes]) * 72 / fig.dpi
    )
    assert (
        bounds.shape == (len(ids), 4)
        and np.max(np.ptp(bounds[:, [0, 2]], axis=0)) < 1.5
    )
    gaps = bounds[:-1, 1] - bounds[1:, 3]
    assert np.min(gaps) > 0 and np.ptp(gaps) < 1.5
    fig.savefig(OUTPUT / (name + ".pdf"), dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUTPUT / (name + ".svg"), dpi=600, metadata={"Date": None})
    fig.savefig(
        OUTPUT / (name + ".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"}
    )
    fig.savefig(OUTPUT / (name + ".png"), dpi=300)
    plt.close(fig)


def sva():
    z = rows("sites.tsv")
    assert [int(r["CpG"]) for r in z] == list(range(1, 83))
    sites = {r["key"]: r for r in z}
    assert len(sites) == 82 and all(
        int(r["offsetB0"]) - int(r["offsetA0"]) == int(r["delta"]) for r in z
    )
    paths = {r["path"]: r for r in rows("annotated.tsv")}
    assert len(paths) == len({p.split("#")[0] for p in paths}) == 99
    values = {}
    for panel, fn in [
        ("initial", "matched-cells.tsv"),
        ("additional", "additional-cells.tsv"),
    ]:
        for r in rows(fn):
            path = r["path"]
            info = paths[path]
            arm = info["group"]
            assert (
                info["panel"] == panel
                and r["arm"] == {"A": "primary", "B": "other"}[arm]
            )
            assert info["assembly"] == r["assembly"] and info["contig"] == r["contig"]
            assert (
                int(info["end0"]) - int(info["start0"]) == {"A": 1580, "B": 1620}[arm]
            )
            key = r["graph_cpg"]
            site = sites[key]
            pos = int(r["position1"]) - 1
            assert pos == int(info["start0"]) + int(site["offset" + arm + "0"])
            assert int(site["inside_repeat"]) == int(
                int(info["alignedStart0"]) <= pos
                and pos + 2 <= int(info["alignedEnd0"])
            )
            assert r["status"] == "measured" and 0 <= float(r["percent"]) <= 100
            cell = values.setdefault((panel, arm, key), {})
            assert path not in cell
            cell[path] = float(r["percent"])
    for (panel, arm), n in [
        (("initial", "A"), 14),
        (("initial", "B"), 14),
        (("additional", "A"), 43),
        (("additional", "B"), 28),
    ]:
        for key, site in sites.items():
            cell = values[panel, arm, key]
            assert len(cell) == n and mean(cell.values()) == float(
                site[panel + "_" + arm]
            )

    x = np.arange(1, 83)
    shift = np.array([int(r["delta"]) for r in z])
    assert list(shift) == [0] * 37 + [40] * 45
    assert [r["inside_repeat"] for r in z] == ["1"] * 80 + ["0"] * 2
    fig, axs = plt.subplots(
        3,
        1,
        figsize=(183 / 25.4, 115 / 25.4),
        gridspec_kw={"height_ratios": [0.57, 1, 1]},
    )
    fig.subplots_adjust(left=0.114, right=0.976, bottom=0.105, top=0.903, hspace=0.64)
    colors = [blue, rust]
    a, b, c = axs
    for ax in axs:
        ax.set(xlim=(0.3, 82.75))
        ax.axvspan(80.5, 82.75, facecolor="#D8E3EA", zorder=0)
        ax.axvline(37.5, lw=0.68, color=grey, ls="--", zorder=1)
        ax.grid(axis="y", color=pale, lw=0.4)
        ax.set_axisbelow(True)
        ax.set_xticks([1, 10, 20, 30, 37, 40, 50, 60, 70, 80])
        ax.tick_params(labelbottom=ax == c)
    letter(a, "a", -0.11, 1.18)
    a.set(ylim=(-10, 55), yticks=[0, 40], ylabel="Shift (bp)")
    a.scatter(x, shift, s=8, c=teal, lw=0)
    a.text(18, 17, "37 unchanged", ha="center", size=7, weight="bold", color=teal)
    a.text(
        59, 13, "45 shifted by 40 bp", ha="center", size=7, weight="bold", color=teal
    )
    a.text(
        1,
        1.21,
        "Gray shows two sites outside the annotated SVA.",
        size=6.5,
        ha="right",
        color=grey,
        transform=a.transAxes,
    )
    for j, (ax, panel) in enumerate([(b, "initial"), (c, "additional")]):
        letter(ax, "bc"[j], -0.11, 1.13)
        ax.set(ylim=(0, 102), yticks=[0, 25, 50, 75, 100], ylabel="Methylation (%)")
        for i, arm in enumerate(["A", "B"]):
            vals = [float(r[panel + "_" + arm]) for r in z]
            n = [[14, 14], [43, 28]][j][i]
            ax.plot(
                x,
                vals,
                color=colors[i],
                marker=["o", "D"][i],
                markersize=2.45,
                markeredgewidth=0,
                lw=0.74,
                label=["1,580", "1,620"][i] + " bp (n = " + str(n) + ")",
                zorder=3 + i,
            )
        ax.legend(
            ncol=2,
            bbox_to_anchor=(1, 1.082),
            loc="lower right",
            fontsize=7,
            borderaxespad=0,
            handlelength=1.6,
            handletextpad=0.5,
        )
    c.set_xlabel("Shared CpGs in graph order", labelpad=4)
    save(fig, "Figure-S6", "abc")


if __name__ == "__main__":
    sva()

print("Figure S6 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
