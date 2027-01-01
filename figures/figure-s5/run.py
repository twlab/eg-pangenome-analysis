"""Recreate Figure S5 using all 14 paired AluYb8 haplotypes and 15 aligned CpGs."""
from pathlib import Path
import csv
import runpy
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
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
    # Matching column edges and row edges on the 2 by 2 grid.
    assert len(fig.axes) == len(ids)
    a, b, c, d = [ax.get_window_extent().extents * 72 / fig.dpi for ax in fig.axes]
    for top, bottom in ((a, c), (b, d)):
        assert np.max(np.abs(top[::2] - bottom[::2])) < 1.5 and top[1] > bottom[3]
    for left, right in ((a, b), (c, d)):
        assert np.max(np.abs(left[1::2] - right[1::2])) < 1.5 and left[2] < right[0]
    fig.savefig(OUTPUT / (name + ".pdf"), dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUTPUT / (name + ".svg"), dpi=600, metadata={"Date": None})
    fig.savefig(
        OUTPUT / (name + ".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"}
    )
    fig.savefig(OUTPUT / (name + ".png"), dpi=300)
    plt.close(fig)


def alu():
    records = rows("sites.tsv")
    donors = rows("paired.tsv")
    m = {r["path"]: {} for r in donors}
    for r in records:
        m[r["path"]][int(r["MICB_node_C1"])] = [
            float(r[k + "_percent"]) for k in ["MICB", "other"]
        ]
    assert len(records) == 210 and len({r["path"].split("#")[0] for r in donors}) == 14
    assert [r["panel"] for r in donors] == ["initial"] * 5 + ["additional"] * 9
    coords = sorted(next(iter(m.values())))
    data = np.array([[x[q] for q in coords] for x in m.values()])
    assert data.shape == (14, 15, 2)
    assert np.all((0 <= data) & (data <= 100))
    assert all(set(x) == set(coords) for x in m.values())
    assert np.allclose(
        data.mean(axis=1),
        [[float(r["MICB_mean"]), float(r["other_mean"])] for r in donors],
        rtol=0,
        atol=1e-9,
    )
    fig, axs = plt.subplots(
        2, 2, figsize=(183 / 25.4, 128 / 25.4), gridspec_kw={"height_ratios": [1.17, 1]}
    )
    fig.subplots_adjust(
        left=0.128, right=0.969, bottom=0.105, top=0.85, wspace=0.32, hspace=0.56
    )
    cmap = LinearSegmentedColormap.from_list(
        "meth", ["#eff4fa", "#b8dceb", "#5da5c5", "#256d9b", "#14395d"]
    )
    fig.text(0.13, 0.952, "Methylation (%)", weight="bold")
    for j in range(101):
        fig.add_artist(
            Rectangle(
                (0.265 + 0.0023 * j, 0.948),
                0.00265,
                0.022,
                fc=cmap(j / 100),
                ec="none",
                transform=fig.transFigure,
            )
        )
    for j in [0, 50, 100]:
        fig.text(0.266 + 0.0023 * j, 0.937, str(j), ha="center", va="top", size=6.5)
    fig.text(
        0.97,
        0.952,
        "14 paired haplotypes     15 corresponding CpGs",
        ha="right",
        color=grey,
    )
    a, b, c, d = axs.flat
    for j, ax in enumerate([a, b]):
        letter(ax, "ab"[j], -0.29, 1.055)
        ax.pcolormesh(
            np.arange(16),
            np.arange(15),
            data[:, :, j],
            cmap=cmap,
            vmin=0,
            vmax=100,
            edgecolor="white",
            linewidth=0.35,
        )
        ax.set(ylim=(14, 0), xticks=np.arange(15) + 0.5, yticks=np.arange(14) + 0.5)
        ax.set_xticklabels(
            [str(v) if i % 2 == 0 else "" for i, v in enumerate(coords)], size=6.7
        )
        ax.set_yticklabels(list(m), size=6.3)
        ax.tick_params(length=0, pad=2.4)
        ax.set_xlabel("Cytosine position in the aligned segment (bp)", labelpad=5)
        for edge in ax.spines.values():
            edge.set_visible(False)
        ax.axhline(5, linewidth=0.7, color=grey)
    letter(c, "c", -0.29, 1.065)
    letter(d, "d", -0.29, 1.065)
    ys = np.arange(len(m))
    means = data.mean(axis=1)
    c.set(yticks=ys, ylim=(13.6, -0.6), xlim=(0, 100), xticks=[0, 25, 50, 75, 100])
    c.set_yticklabels(list(m), size=6.3)
    c.tick_params(axis="y", length=0, pad=2.5)
    c.hlines(ys, means[:, 0], means[:, 1], color="#95ACB8", lw=0.85)
    c.axhline(4.5, color=pale, lw=0.6)
    for i, col in enumerate([blue, rust]):
        c.scatter(
            means[:, i],
            ys,
            s=12,
            marker=["o", "D"][i],
            c=col,
            label=["MICB", "Second locus"][i],
            zorder=4,
            edgecolors="none",
            clip_on=False,
        )
    c.legend(
        loc="lower left",
        ncol=2,
        bbox_to_anchor=(0, 0.994),
        fontsize=6.6,
        borderaxespad=0,
        handlelength=1.2,
        handletextpad=0.4,
        columnspacing=1.3,
    )
    c.set_xlabel("Mean methylation (%)")
    d.spines["bottom"].set_visible(False)
    d.axhline(0, lw=0.65, color=grey)
    for i, z in enumerate(rows("contexts.tsv")):
        ix = [coords.index(int(j)) for j in z["MICB_C_positions1"].split(",")]
        assert (int(z["flank_bp_each_side"]), len(ix)) == [
            (0, 15),
            (5, 13),
            (10, 10),
            (20, 5),
        ][i]
        pp = np.diff(data[:, ix, :].mean(axis=1), axis=1).ravel()
        assert np.isclose(pp.mean(), float(z["mean_delta_pp"]))
        assert len(pp) == 14 and np.all(pp > 0)
        d.scatter(
            np.full(len(pp), i) + np.linspace(-0.19, 0.19, len(pp)),
            pp,
            s=10,
            c="#478B96",
            edgecolor="white",
            lw=0.25,
            zorder=3,
        )
        d.hlines(np.median(pp), i - 0.31, i + 0.31, color=navy, lw=1.4, zorder=4)
    d.set(xlim=(-0.5, 3.5), xticks=range(4), ylim=(0, 100), yticks=[0, 25, 50, 75, 100])
    d.set_xticklabels(["All 15", "5 bp (13)", "10 bp (10)", "20 bp (5)"], size=6.5)
    d.set_ylabel("Second locus − MICB (pp)", labelpad=2)
    d.set_xlabel("Identical flank on each side (sites retained)")
    d.text(
        0,
        1.023,
        "Each dot is one pair. Lines show medians.",
        fontsize=6.5,
        color=grey,
        transform=d.transAxes,
    )
    for ax in (c, d):
        ax.set_axisbelow(True)
        ax.grid(axis="x" if ax == c else "y", color=pale, lw=0.42)
        ax.spines["left"].set_visible(ax == d)
    save(fig, "Figure-S5", "abcd")


if __name__ == "__main__":
    alu()

print("Figure S5 checks passed. Wrote PDF, SVG, TIFF and PNG to", OUTPUT)
