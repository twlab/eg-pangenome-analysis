"""Recalculate the differences and percentile intervals in panels b and d."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean

import numpy as np

INPUT = Path(__file__).resolve().parent / "input"
LOCUS = "chr7:157558083"
FOCAL = "179112244+:28/179112245+:1"
if not __debug__:
    raise RuntimeError("Run without Python optimization so data checks remain active.")


def load(name):
    with (INPUT / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["locus"] == LOCUS]


def check(row, cells, minimum=1):
    """Weight donors equally. A region may contribute several observations per donor."""
    grouped = defaultdict(list)
    for c in cells:
        grouped[c["sample"]].append(c)
    deltas = [
        mean(float(x["I"]) for x in group) - mean(float(x["D"]) for x in group)
        for group in grouped.values()
        if len(group) >= minimum
    ]
    assert len(deltas) == int(row["n"])
    assert sum(v > 0 for v in deltas) == int(row["positive"])
    # Reinitialize the generator for each interval, preserving source row order.
    rng = np.random.default_rng(20270101)
    draws = rng.choice(deltas, (10000, len(deltas))).mean(axis=1)
    low, high = np.percentile(draws, [2.5, 97.5])
    np.testing.assert_allclose(
        [mean(deltas), low, high],
        [float(row[k]) for k in ("delta", "low", "high")],
        rtol=0,
        atol=1e-10,
    )


cells = load("cpg")
sites = load("sites")
regions = load("regions")
assert len(cells) == len({(r["sample"], r["graph_cpg"]) for r in cells})
assert all(float(r["I"]) - float(r["D"]) == float(r["delta"]) for r in cells)
for r in sites:
    check(
        r,
        [
            c
            for c in cells
            if c["panel"] == r["panel"] and c["graph_cpg"] == r["graph_cpg"]
        ],
    )
for r in load("focal"):
    if r["subset"] == "all":
        check(
            r,
            [c for c in cells if c["panel"] == r["panel"] and c["graph_cpg"] == FOCAL],
        )
for r in regions:
    subset = r["comparison"]
    if subset not in ("near", "outer", "without_focal"):
        continue
    band = "outer" if subset == "outer" else "near"
    group = [
        c
        for c in cells
        if c["panel"] == r["panel"]
        and c["band"] == band
        and (subset != "without_focal" or c["graph_cpg"] != FOCAL)
    ]
    check(r, group, int(r["minimum_sites"]))
print("Validated 42 site estimates, two focal estimates and six regional estimates.")
