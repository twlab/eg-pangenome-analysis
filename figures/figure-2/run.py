"""Reproduce Figure 2 from paired Alu-bearing and direct-path measurements."""
import csv
import hashlib
from collections import defaultdict
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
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


def select(rows, **fields):
    return [r for r in rows if all(str(r[k]) == str(v) for k, v in fields.items())]


def one(rows, **kw):
    (r,) = select(rows, **kw)
    return r


def avg(r):
    return r["mean"]


def dist(r):
    return int(r["distance"]) * (-1 if r["side"] == "left" else 1)


navy, mid, thin = "#192f44", "#455b71", "#cbd4dd"
teal, rust = "#086872", "#ad4c1f"
cm = LinearSegmentedColormap.from_list(
    "Paired", ["#85431c", "#dc985e", "#fcf9f2", "#63b6b5", "#004757"], N=257
)
cm.set_bad("#959ca7")
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.linewidth": 0.65,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": mid,
        "text.color": navy,
        "xtick.color": mid,
        "ytick.color": mid,
        "axes.labelcolor": navy,
        "legend.frameon": False,
    }
)

# DejaVu Sans needs more space beside the scale and donor counts.
label_scale = 0.94 if FontProperties().get_name() == "DejaVu Sans" else 1.0
c7, c5 = "chr7:157558083", "chr5:3995080"


def stats(values, tag):
    """Reproduce the original donor resampling stream for each plotted estimate."""
    values = np.asarray(values, dtype=float)
    assert np.isfinite(values).all() and len(values)
    lo = hi = None
    if len(values) >= 5:
        # This prefix belongs to the original seed and must be preserved.
        digest = hashlib.sha256(("20E|" + tag).encode()).hexdigest()
        rng = np.random.default_rng(int(digest[:16], 16))
        draws = rng.choice(values, (10_000, len(values))).mean(axis=1)
        lo, hi = np.percentile(draws, [2.5, 97.5])
    return dict(
        n=len(values), mean=values.mean(), positive=int((values > 0).sum()), low=lo, high=hi
    )


def summarize():
    """Recompute within-donor contrasts, then resample donors in source order."""
    pairs = read("pairs")
    assert len(pairs) == len({(r["locus"], r["sample"], r["graph_cpg"]) for r in pairs}) == 4324
    for r in pairs:
        assert r["side"] in ("left", "right")
        assert max(int(r["distance1"]), int(r["distance2"])) < 300
        a, b = float(r["first"]), float(r["second"])
        assert 0 <= a <= 100 and 0 <= b <= 100
        r["delta"] = a - b

    regions, sites, focal = [], [], []
    for locus in dict.fromkeys(r["locus"] for r in pairs):
        donors, cpgs = defaultdict(list), defaultdict(list)
        for r in select(pairs, locus=locus):
            donors[r["sample"]].append(r["delta"])
            cpgs[r["graph_cpg"]].append(r)
        regional = [np.mean(group) for group in donors.values() if len(group) >= 5]
        summary = stats(regional, locus + "Alu/directnear5")
        regions.append(dict(locus=locus, **summary))
        if locus not in (c7, c5):
            continue
        for cpg, group in cpgs.items():
            distance = int(np.median([int(r["distance1"]) for r in group]))
            sites.append(
                dict(
                    locus=locus,
                    graph_cpg=cpg,
                    side=group[0]["side"],
                    distance=distance,
                    reference_C0=group[0]["reference_C0"],
                    **stats([r["delta"] for r in group], locus + cpg),
                )
            )

    # The +76 CpG lies at zero-based reference cytosine 157558158.
    for subset in ("initial", "additional"):
        group = select(pairs, locus=c7, split=subset, reference_C0=157558158)
        assert all(r["side"] == "right" and r["distance1"] == "76" for r in group)
        focal.append(
            dict(
                locus=c7,
                subset=subset,
                **stats([r["delta"] for r in group], c7 + "Alu/direct" + subset + "False"),
            )
        )
    assert [r["n"] for r in focal] == [31, 75]
    assert [r["positive"] for r in focal] == [30, 71]
    assert [round(r["mean"], 1) for r in focal] == [29.2, 31.3]
    assert len(regions) == 8 and sum(r["n"] >= 10 for r in regions) == 7
    plotted = [r for r in pairs if r["locus"] in (c7, c5)]
    assert len(plotted) == 2863 and len(sites) == 29
    write("site_means", sites)
    write("regions", regions)
    write("focal", focal)
    write("differences", plotted)
    return plotted, sites, regions, focal


def render():
    pairs, site_means, regs, focal = summarize()
    unpaired = read("unpaired")
    assert len(unpaired) == 3 and all(
        r["locus"] == c7
        and r["second_bases"] == "CA"
        and r["first_bases"] == "CG"
        and r["distance1"] == "281"
        for r in unpaired
    )
    shot = plt.imread(INPUT / "ptprn2.png")
    sh = 174 * shot.shape[0] / shot.shape[1]
    H = 125 + sh + 7
    fig = plt.figure(figsize=(180 / 25.4, H / 25.4), dpi=300)
    gs = fig.add_gridspec(
        5,
        2,
        left=14 / 180,
        right=176 / 180,
        bottom=12 / H,
        top=118 / H,
        height_ratios=[21, 7, 24, 23, 31],
        hspace=0,
        wspace=22 / 70,
    )

    def ax(x, y, w, h):
        a = fig.add_subplot(gs[{97: 0, 66: 2, 12: 4}[y], X.index(x)])
        a.tick_params(length=2, width=0.5, pad=2, labelsize=6.6)
        return a

    def text(x, y, t, **kw):
        return fig.text(x / 180, y / H, t, va="center", **kw)

    def letter(x, y, L):
        [A, B, C, D, E, F][ord(L) - 98].text(
            (x - 11.6) / 180,
            y / H,
            L,
            transform=fig.transFigure,
            va="center",
            fontweight="bold",
            fontsize=10,
        )

    def error(a, x, r, color, vertical=True, marker="o"):
        m = avg(r)
        err = [[m - float(r["low"])], [float(r["high"]) - m]]
        a.errorbar(
            *((x, m) if vertical else (m, x)),
            **({"yerr": err} if vertical else {"xerr": err}),
            color=color,
            marker=marker,
            markersize=3.3,
            elinewidth=1.0,
            capthick=0.8,
            capsize=1.4,
            zorder=5,
        )

    X = [14, 106]
    W = 70
    A, B = [ax(x, 97, W, 21) for x in X]
    C, D = [ax(x, 66, W, 24) for x in X]
    E, F = [ax(x, 12, W, 31) for x in X]
    groups = []
    for i, (k, a, b, x) in enumerate(zip([c7, c5], [A, B], [C, D], X)):
        sites = sorted(select(site_means, locus=k), key=dist)
        p = select(pairs, locus=k)
        labels = [dist(r) for r in sites]
        n = len(labels)
        cut = sum(v < 0 for v in labels)
        data = {(r["sample"], r["graph_cpg"]): float(r["delta"]) for r in p}
        assert len(data) == len(p)
        names = sorted({r[0] for r in data})
        groups.append(set(names))
        M = np.asarray([[data.get((s, r["graph_cpg"]), np.nan) for r in sites] for s in names])
        means = np.nanmean(M, axis=1)
        order = np.argsort(means, kind="stable")
        assert M.shape == [(106, 21), (80, 8)][i] and np.isnan(M).sum() == [3, 0][i]
        missing = {(names[ii], sites[jj]["graph_cpg"]) for ii, jj in zip(*np.where(np.isnan(M)))}
        assert missing == {(r["sample"], r["graph_cpg"]) for r in select(unpaired, locus=k)}
        assert np.allclose(np.nanmean(M, axis=0), [avg(r) for r in sites], rtol=0, atol=1e-10)
        summary = one(regs, locus=k)
        assert np.isclose(means.mean(), avg(summary)) and sum(means > 0) == int(summary["positive"])
        print(k, M.shape, "mean", means.mean(), "higher", sum(means > 0))
        letter(x, 121, "bc"[i])
        a.set(xlim=(0, n), ylim=(-10, 50), yticks=[0, 20, 40], xticks=[])
        a.spines["bottom"].set_visible(False)
        a.axhline(0, lw=0.65, color=mid)
        a.axvline(cut, color=mid, ls=(0, (2, 2)), lw=0.65)
        a.set_ylabel("Mean difference (pp)", fontsize=7, labelpad=2)
        for j, r in enumerate(sites):
            highlight = dist(r) == [76, -5][i]
            error(a, j + 0.5, r, rust if highlight else teal, True, "D" if highlight else "o")
            if highlight:
                a.text(
                    j + 0.5 + (0.80 if i == 0 else -0.64),
                    avg(r) + 6,
                    ["+76", "−5"][i],
                    color=rust,
                    fontweight="bold",
                    va="center",
                )
        letter(x, 93.5, "de"[i])
        b.imshow(
            M[order],
            origin="lower",
            interpolation="none",
            vmin=-100,
            vmax=100,
            extent=(0, n, 0.5, len(names) + 0.5),
            aspect="auto",
            cmap=cm,
        )
        for spine in b.spines.values():
            spine.set_visible(False)
        b.axvline(cut, color="white", lw=2)
        b.axvline(cut, color=navy, lw=0.65)
        b.set_yticks([1, len(names) // 2, len(names)])
        b.set_ylabel("Donor rank", labelpad=2)
        b.set_xticks(
            np.arange(n) + 0.5,
            labels=[f"{d:+}".replace("-", "−") for d in labels],
            rotation=90,
            ha="right",
            va="center",
            rotation_mode="anchor",
        )
        b.tick_params(axis="x", labelsize=6.4, length=1.7, pad=1.2)
        b.set_xlabel("CpG distance from junction (bp)", labelpad=2, fontsize=7)
        for tick, d in zip(b.get_xticklabels(), labels):
            if d == [76, -5][i]:
                tick.set_color(rust)
                tick.set_fontweight("bold")
    assert len(groups[0] & groups[1]) == 40
    text(22, 51.6, "Alu-bearing minus direct (percentage points)", fontsize=7 * label_scale)
    for j in range(120):
        fig.add_artist(
            Rectangle(
                ((84 + j * 0.39) / 180, 50.5 / H),
                0.4 / 180,
                2.4 / H,
                transform=fig.transFigure,
                facecolor=cm(j / 119),
                edgecolor="none",
                lw=0,
            )
        )
    text(83, 51.6, "−100", ha="right", fontsize=6.5)
    text(132, 51.6, "+100", fontsize=6.5)
    fig.add_artist(
        Rectangle(
            (145 / 180, 50.5 / H),
            2.4 / 180,
            2.4 / H,
            transform=fig.transFigure,
            facecolor="#959ca7",
            lw=0,
        )
    )
    text(149, 51.6, "Unpaired", fontsize=6.5)
    letter(14, 47, "f")
    letter(106, 47, "g")
    E.set(xlim=(-105, 105), ylim=(-0.5, 1.5), yticks=[], xticks=[-100, -50, 0, 50, 100])
    E.axvline(0, lw=0.7, color=thin)
    E.spines["left"].set_visible(False)

    def jitter(count):
        # Low-discrepancy vertical offsets for display only. The x values are observed donor differences.
        return 0.28 * ((np.arange(count) * 0.61803398875) % 1 - 0.5)

    for j, group in enumerate(["initial", "additional"]):
        z = one(focal, subset=group)
        vals = [
            float(r["delta"]) for r in select(pairs, locus=c7, split=group, reference_C0=157558158)
        ]
        assert len(vals) == int(z["n"]) and np.isclose(np.mean(vals), avg(z))
        y = 1 - j
        E.text(
            -102,
            y + 0.25,
            group.capitalize() + " (n = " + str(len(vals)) + ")",
            fontsize=6.9,
            va="center",
        )
        E.scatter(vals, y + jitter(len(vals)) - 0.13, s=6.6, ec="none", color="#517e9f", alpha=0.73)
        error(E, y + 0.24, z, rust, False, "D")
    E.set_xlabel("Paired difference (pp)", labelpad=2)
    F.set(xlim=(-32, 29), ylim=(-0.6, 7.6), yticks=[], xticks=[-5, 0, 10, 20])
    F.spines["left"].set_visible(False)
    F.spines["bottom"].set_bounds(-6, 28)
    F.axvline(0, lw=0.65, color=mid)
    for j, r in enumerate(sorted(regs, key=lambda r: -avg(r) if int(r["n"]) >= 10 else 100)):
        y = 7 - j
        k = r["locus"]
        clr = teal if k in (c7, c5) else mid
        F.text(-32, y, k, fontsize=6.5 * label_scale, va="center", color=clr)
        F.text(
            -8, y, "n = " + str(r["n"]), fontsize=6.5 * label_scale, va="center", ha="right", color=clr
        )
        if int(r["n"]) >= 10:
            error(F, y, r, clr, False)
        else:
            F.text(2, y, "Below threshold", va="center", fontsize=6.4, color=mid)
    F.set_xlabel("Mean difference (pp)", labelpad=2)
    F.xaxis.set_label_coords(0.721, -0.20)
    ui = fig.add_axes([2.4 / 180, 125 / H, 174 / 180, sh / H])
    ui.imshow(shot, interpolation="none", aspect="auto")
    ui.set_axis_off()
    ui.text(
        2.4 / 180,
        (H - 3) / H,
        "a",
        transform=fig.transFigure,
        va="center",
        fontweight="bold",
        fontsize=10,
    )
    fig.canvas.draw()

    # Check both columns in physical points, including each site chart and heatmap.
    for column in [(A, C, E), (B, D, F)]:
        edges = np.array([(ax.get_position().x0, ax.get_position().x1) for ax in column])
        assert np.ptp(edges, axis=0).max() * fig.get_figwidth() * 72 <= 1.5
    return fig


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable the data checks.")
    OUTPUT.mkdir(exist_ok=True)
    fig = render()
    fig.savefig(OUTPUT / "Figure2.png", dpi=300)
    fig.savefig(OUTPUT / "Figure2.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUTPUT / "Figure2.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUTPUT / "Figure2.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("Wrote Figure2 and source tables to", OUTPUT)


if __name__ == "__main__":
    main()
