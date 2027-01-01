"""Recompute the four plotted comparisons from paired methylation measurements."""
import csv
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

INPUT = Path(__file__).resolve().parent / "input"
ALU = "Alu/direct"
CONTROL = "direct/direct"
if not __debug__:
    raise RuntimeError("Run without Python optimization so data checks remain active.")


def read(name):
    with (INPUT / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def rng(tag):
    # Preserve the study seed namespace so each contrast uses exactly its original draws.
    digest = hashlib.sha256(("20E|" + tag).encode()).hexdigest()
    return np.random.default_rng(int(digest[:16], 16))


def draws(generator, v):
    return generator.choice(v, (10000, len(v))).mean(axis=1)


def check(row, values, tag):
    assert len(values) == int(row["n"])
    assert np.isclose(np.mean(values), float(row["mean"]), rtol=0, atol=1e-10)
    if len(values) < 5:
        assert row["low"] == row["high"] == ""
        return
    ci = np.percentile(draws(rng(tag), values), [2.5, 97.5])
    np.testing.assert_allclose(
        ci, [float(row["low"]), float(row["high"])], rtol=0, atol=1e-10
    )


def donor_means(rows, minimum, absolute=False):
    grouped = defaultdict(list)
    for r in rows:
        grouped[r["sample"]].append(abs(r["delta"]) if absolute else r["delta"])
    return np.array([np.mean(v) for v in grouped.values() if len(v) >= minimum])


pairs = defaultdict(dict)
for r in read("pairs"):
    if r["included"] == "1":
        group = pairs[r["locus"], r["group"]]
        assert r["sample"] not in group
        group[r["sample"]] = r["split"]

cells = defaultdict(list)
for r in read("sites"):
    k = r["locus"], r["group"]
    assert pairs[k][r["sample"]] == r["split"]
    if r["first"] and r["second"]:
        r["delta"] = float(r["first"]) - float(r["second"])
        cells[k, r["band"]].append(r)

regions = {(r["locus"], r["contrast"]): r for r in read("regions") if r["group"] == ALU}
controls = read("controls")
splits = read("split_sites")
for control in controls:
    locus = control["locus"]
    # a. Pool pairs within donors before calculating each regional mean.
    for band in ("near", "outer"):
        values = donor_means(cells[(locus, ALU), band], 5)
        check(regions[locus, band + "5"], values, locus + ALU + band + "5")

    # b. Both groups must have measurements at a site for at least 80% of donors.
    panels = []
    for group in (ALU, CONTROL):
        counts = Counter(r["graph_cpg"] for r in cells[(locus, group), "near"])
        n = len(pairs[locus, group])
        assert n >= 10
        panels.append({site for site, count in counts.items() if count >= 0.8 * n})
    common = panels[0] & panels[1]
    assert len(common) == int(control["n_sites"]) > 0
    a, b = [
        donor_means(
            [r for r in cells[(locus, group), "near"] if r["graph_cpg"] in common],
            len(common),
            absolute=True,
        )
        for group in (ALU, CONTROL)
    ]
    assert (len(a), len(b)) == (int(control["n_Alu"]), int(control["n_direct"]))
    generator = rng(locus + "control")
    lo, hi = np.percentile(draws(generator, a) - draws(generator, b), [2.5, 97.5])
    np.testing.assert_allclose(
        [a.mean() - b.mean(), lo, hi],
        [float(control[k]) for k in ("difference", "low", "high")],
        rtol=0,
        atol=1e-10,
    )

    # c. Check each signed site difference at the chromosome 5 junction.
    near = cells[(locus, ALU), "near"]
    if locus == "chr5:3995080":
        for r in read("site_means"):
            if r["locus"] == locus:
                site = r["graph_cpg"]
                check(
                    r,
                    [x["delta"] for x in near if x["graph_cpg"] == site],
                    locus + site,
                )

    # d. Choose a site in discovery donors, then evaluate that same site in held-out donors.
    if regions[locus, "near5"]["panel"] == "prior":
        continue
    n = sum(arm == "discovery" for arm in pairs[locus, ALU].values())
    candidates = defaultdict(list)
    for r in near:
        if r["split"] == "discovery":
            candidates[r["graph_cpg"]].append(r["delta"])
    _, chosen = min(
        (-np.mean(v), site)
        for site, v in candidates.items()
        if len(v) >= max(5, 0.8 * n)
    )
    for arm in ("discovery", "test"):
        (row,) = [
            r
            for r in splits
            if r["locus"] == locus and r["split"] == arm and r["selected"] == "1"
        ]
        assert row["graph_cpg"] == chosen
        check(
            row,
            [
                r["delta"]
                for r in near
                if r["split"] == arm and r["graph_cpg"] == chosen
            ],
            locus + arm + chosen,
        )
print(
    "Validated regional and control estimates, chromosome 5 sites and five discovery/test comparisons."
)
