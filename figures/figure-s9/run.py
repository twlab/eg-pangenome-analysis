"""Reproduce Supplementary Figure S9 for the 16 additional chromosome 5 donors."""
import csv
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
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


def summarize():
    """Rebuild the eight-site matrix and both donor-level summaries."""
    obs = read("sites")
    cols = sorted({int(r["offset_bp"]) for r in obs})
    ids = sorted({r["sample"] for r in obs})
    assert len(ids) == 16 and cols == [-21, -5, 52, 125, 173, 218, 226, 285]
    matrix = np.full((len(ids), len(cols)), np.nan)
    walks = {}
    keys = {}
    for r in obs:
        sample = r["sample"]
        offset = int(r["offset_bp"])
        assert walks.setdefault(sample, r["walk_id"]) == r["walk_id"]
        assert keys.setdefault(offset, r["graph_cpg"]) == r["graph_cpg"]
        i, j = ids.index(sample), cols.index(offset)
        a, b = float(r["inserted_pct"]), float(r["direct_pct"])
        assert 0 <= a <= 100 and 0 <= b <= 100 and np.isnan(matrix[i, j])
        r["difference_pp"] = matrix[i, j] = a - b
    assert len(set(walks.values())) == 5
    assert np.isfinite(matrix).sum() == len(obs) == 126
    missing = {(ids[i], cols[j]) for i, j in zip(*np.where(np.isnan(matrix)))}
    unpaired = read("unpaired")
    assert len(unpaired) == 2 and missing == {(r["sample"], -int(r["distance1"])) for r in unpaired}
    assert all(
        r["side"] == "left"
        and r["graph_cpg"] == keys[-21]
        and (r["first_bases"], r["second_bases"]) == ("CG", "CA")
        for r in unpaired
    )
    assert missing == {("HG02280", -21), ("NA18906", -21)}
    write("differences", obs)

    # Preserve the source donor order for bootstrap resampling, then rank for display.
    keep = np.delete(matrix, cols.index(-5), axis=1)
    summaries = []
    means = []
    for panel, values in (("all", matrix), ("omit_minus5", keep)):
        assert np.all(np.isfinite(values).sum(axis=1) >= 5)
        regional = np.array([np.mean(row[np.isfinite(row)]) for row in values])
        means.append(regional)
        seed = 20270101
        draws = np.random.default_rng(seed).choice(regional, (10_000, len(ids))).mean(axis=1)
        low, high = np.percentile(draws, [2.5, 97.5])
        summaries.append(
            dict(
                panel=panel,
                donors=len(ids),
                pairs=int(np.isfinite(values).sum()),
                positive=int(sum(regional > 0)),
                mean_pp=regional.mean(),
                low_pp=low,
                high_pp=high,
                seed=seed,
            )
        )
        print(f"{panel}: {sum(regional>0)}/{len(ids)} positive, mean {regional.mean():+.2f} pp")
    assert [r["positive"] for r in summaries] == [16, 15]
    assert [round(r["mean_pp"], 2) for r in summaries] == [24.25, 20.70]
    write("regional", summaries)
    full, omit = means
    order = np.argsort(-full, kind="stable")
    people = [
        dict(
            sample=ids[i],
            walk_id=walks[ids[i]],
            all_pairs=int(np.isfinite(matrix[i]).sum()),
            all_pp=full[i],
            omit_minus5_pairs=int(np.isfinite(keep[i]).sum()),
            omit_minus5_pp=omit[i],
        )
        for i in order
    ]
    write("donors", people)
    return people, cols, matrix[order], full[order], omit[order]


def render():
    people, cols, matrix, full, omit = summarize()
    ink = "#142e49"
    muted = "#45617b"
    teal = "#006d78"
    rust = "#bb491c"
    gray = "#98a2b1"
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "font.size": 7,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.linewidth": 0.55,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": True,
            "savefig.facecolor": "white",
        }
    )
    w, h = 174, 106
    fig = plt.figure(figsize=(w / 25.4, h / 25.4))
    a = fig.add_axes([26 / w, 19 / h, 68 / w, 75 / h])
    b = fig.add_axes([104 / w, 19 / h, 67 / w, 75 / h])

    def txt(x, y, s, **kw):
        fig.text(x / w, y / h, s, ha="center", va="center", **kw)

    for x, p in [(2, "a"), (99, "b")]:
        txt(x, 101, p, fontsize=10, fontweight="bold")
    txt(11, 97, "Donor", fontweight="bold")
    txt(21.6, 97, "Path", fontweight="bold")
    for ax in a, b:
        ax.set_ylim(15.5, -0.5)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(length=0, pad=3)
        ax.set_yticks([])
        ax.xaxis.tick_top()
        ax.xaxis.set_label_position("top")
    a.set_xlim(-0.5, 7.5)
    cmap = LinearSegmentedColormap.from_list(
        "pp", ["#88421b", "#ce8047", "#f1be8f", "#fbf6ee", "#82c7c2", "#319698", "#005360"], N=513
    )
    for i, r in enumerate(people):
        y = 94 - 75 * (i + 0.5) / 16
        txt(11, y, r["sample"], fontsize=7.1)
        txt(21.6, y, r["walk_id"], fontsize=6.7, color=muted)
        for j, v in enumerate(matrix[i]):
            a.add_patch(
                Rectangle(
                    (j - 0.5, i - 0.5),
                    1,
                    1,
                    facecolor=gray if np.isnan(v) else cmap((v + 100) / 200),
                    edgecolor="white",
                    lw=0.45,
                )
            )
    a.axvline(1.5, color="white", lw=2)
    a.axvline(1.5, color=muted, lw=0.6, ls=(0, (2, 2)))

    def signed(n):
        return f"{n:+d}".replace("-", "−") if n else "0"

    a.set_xticks(range(len(cols)), [signed(x) for x in cols])
    lab = a.get_xticklabels()[cols.index(-5)]
    lab.set_color(rust)
    lab.set_fontweight("bold")
    a.set_xlabel("CpG distance from junction (bp)", labelpad=4, fontsize=7.4)
    b.set_xlim(-10, 50)
    b.set_xticks(range(-10, 51, 10), [signed(x) for x in range(-10, 51, 10)])
    b.set_xlabel("Mean paired difference (percentage points)", labelpad=4, fontsize=7.4)
    for j in range(0, len(people), 2):
        b.axhspan(j - 0.5, j + 0.5, color="#f2f5f7", lw=0)
    for x in range(-10, 51, 10):
        b.axvline(
            x,
            lw=0.8 if x == 0 else 0.4,
            color=muted if x == 0 else "#d6e0e5",
            ls=(0, (2, 2)) if x == 0 else "-",
        )
    # Slightly separate the symbols so that near-ties remain legible.
    for i, (v, u) in enumerate(zip(full, omit)):
        b.plot([v, u], [i - 0.14, i + 0.14], color="#7e90a1", lw=1, zorder=2)
        b.plot(v, i - 0.14, "o", ms=4.2, mew=0.55, mec="white", mfc=teal, zorder=3)
        b.plot(u, i + 0.14, "D", ms=3.35, mew=0.9, mec=rust, mfc="white", zorder=3)
    # Color scale and keys are figure artists, separate from the two aligned data axes.
    for i in range(210):
        fig.add_artist(
            Rectangle(
                ((26 + 46 * i / 210) / w, 11 / h),
                46 / 210 / w * 1.5,
                2.6 / h,
                transform=fig.transFigure,
                color=cmap(i / 209),
                lw=0.1,
            )
        )
    for x, n in [(26, -100), (49, 0), (72, 100)]:
        txt(x, 8.2, signed(n), fontsize=6.8)
    txt(49, 3.6, "Alu-bearing minus direct (percentage points)", fontsize=7.1)
    fig.add_artist(
        Rectangle((79 / w, 11 / h), 4.2 / w, 2.6 / h, transform=fig.transFigure, color=gray, lw=0)
    )
    txt(88.5, 12.3, "CG/CA", fontsize=7)
    for x, m, fill, edge, s in [
        (115, "o", teal, teal, "All shared CpGs"),
        (148, "D", "white", rust, "Without −5"),
    ]:
        fig.add_artist(
            Line2D(
                [x / w],
                [11 / h],
                transform=fig.transFigure,
                marker=m,
                ms=4,
                mfc=fill,
                mec=edge,
                mew=0.9,
                ls="none",
            )
        )
        fig.text((x + 2.7) / w, 11 / h, s, va="center", fontsize=7.1)
    fig.canvas.draw()

    # Both panels must have identical donor row positions.
    edges = np.array([(ax.get_position().y0, ax.get_position().y1) for ax in (a, b)])
    assert np.ptp(edges, axis=0).max() * fig.get_figheight() * 72 <= 1.5
    return fig


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable the data checks.")
    OUTPUT.mkdir(exist_ok=True)
    fig = render()
    fig.savefig(OUTPUT / "Figure-S9.png", dpi=300)
    fig.savefig(OUTPUT / "Figure-S9.pdf", dpi=600)
    fig.savefig(OUTPUT / "Figure-S9.svg")
    fig.savefig(OUTPUT / "Figure-S9.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("Wrote Figure-S9 and source tables to", OUTPUT)


if __name__ == "__main__":
    main()
