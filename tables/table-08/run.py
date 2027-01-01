"""Rebuild donor-weighted regional means, percentile intervals and matched controls."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import fmean
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import junction, publish, read, require, signed


def interval(locus, values):
    # Retain the study's seed string and first occurrence order of measured donors.
    seed = sha256(f"20E|{locus}Alu/directnear5".encode()).hexdigest()[:16]
    rng = np.random.default_rng(int(seed, 16))
    means = rng.choice(values, (10000, len(values))).mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return f"{signed(lo)} to {signed(hi)}"


def controls(groups):
    # The denominator of the 80% rule includes donors without a measured pair.
    panels = []
    for group in groups:
        count = Counter(site for donor in group.values() for site in donor)
        panels.append({key for key, n in count.items() if n >= 0.8 * len(group)})
    common = set.intersection(*panels)
    require(common, "Empty common CpG panel")
    results = []
    for group in groups:
        means = [
            fmean(abs(donor[k]) for k in common)
            for donor in group.values()
            if common.issubset(donor)
        ]
        require(len(means) >= 10, "Too few complete controls")
        results.append(means)
    a, b = results
    return f"{len(a)} / {len(b)}", signed(fmean(a) - fmean(b))


def main():
    loci = sorted(read(HERE / "input/selection.tsv"), key=lambda r: r["set"] == "enriched")
    samples = defaultdict(set)
    data = defaultdict(dict)
    for r in read(HERE / "input/donors.tsv"):
        samples[r["locus"], r["group"]].add(r["sample"])
    for r in read(HERE / "input/proximal.tsv"):
        key = r["locus"], r["group"]
        s, cpg = r["sample"], r["graph_cpg"]
        require(s in samples[key], "Unknown sample")
        if r["first"] and r["second"]:
            donor = data[key].setdefault(s, {})
            require(cpg not in donor, "Duplicate CpG")
            donor[cpg] = float(r["first"]) - float(r["second"])
    for key, donors in samples.items():
        for donor in sorted(donors):
            data[key].setdefault(donor, {})
    rows = []
    for record in loci:
        k = record["locus"]
        a, d = data[k, "Alu/direct"], data[k, "direct/direct"]
        eligible = [fmean(s.values()) for s in a.values() if len(s) >= 5]
        mean, ci = "—", "—"
        if len(eligible) >= 10:
            mean, ci = signed(fmean(eligible)), interval(k, eligible)
        rows.append([junction(k), f"{len(eligible)} / {len(a)}", mean, ci, *controls([a, d])])
    publish(
        HERE, ["GRCh38 junction", "Eligible", "Mean", "95% interval", "A / D", "Contrast"], rows
    )


if __name__ == "__main__":
    main()
