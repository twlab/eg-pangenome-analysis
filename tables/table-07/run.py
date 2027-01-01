"""Summarize proximal matched sites at the initial six insertion loci."""
from collections import defaultdict
from pathlib import Path
from statistics import fmean
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import junction, publish, read, require, signed


def main():
    data = defaultdict(dict)
    repeats = defaultdict(set)
    for r in read(HERE / "input/selection.tsv"):
        k, sample = r["locus"], r["sample"]
        require(sample not in data[k], "Duplicate donor")
        repeats[k].add(r["repeat"].split("#")[0])
        retained = r["annotation"] == r["signal"] == "1"
        data[k][sample] = {} if retained else None
    for r in read(HERE / "input/proximal.tsv"):
        sites = data[r["locus"]][r["sample"]]
        key = r["graph_cpg"]
        require(sites is not None and key not in sites, "Invalid donor or duplicate CpG")
        if r["I"] and r["D"]:
            sites[key] = float(r["I"]) - float(r["D"])
    rows = []
    for k, donors in data.items():
        (name,) = repeats[k]
        if name.startswith("SVA"):
            name = "SVA"
        retained = [s for s in donors.values() if s is not None]
        eligible = [fmean(s.values()) for s in retained if len(s) >= 5]
        result = signed(fmean(eligible)) if len(eligible) >= 10 else "—"
        rows.append(
            [
                junction(k),
                name,
                len(donors),
                len(retained),
                sum(map(len, retained)),
                len(eligible),
                result,
            ]
        )
    publish(
        HERE,
        ["GRCh38 junction", "Repeat", "Selected", "Retained", "Pairs", "Eligible", "Mean"],
        rows,
    )


if __name__ == "__main__":
    main()
