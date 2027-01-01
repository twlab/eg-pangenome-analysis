"""Apply the two observed graph intervals to fixed native MICB measurements."""
from math import fsum
from pathlib import Path
from statistics import fmean
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require


def main():
    intervals = {r["path"]: r for r in read(HERE / "input/intervals.tsv")}
    donor, ref = intervals["HG00438#1"], intervals["GRCh38#0"]
    calls = {
        int(r["native_c_1based"]) - 1: float(r["ont_5mc_percent"])
        for r in read(HERE / "input/cpg.tsv")
    }
    signals = list(read(HERE / "input/signals.tsv"))
    rows, panels = [], []
    for prefix, graph in [("pgb", "Minigraph"), ("mc", "Minigraph–Cactus")]:
        # Convert all measurements to zero-based, half-open coordinates.
        start, end = (int(donor[prefix + "_" + k]) for k in ("start0", "end0"))
        junction = int(ref[prefix + "_start0"])
        require(
            end - start == 178 and junction == int(ref[prefix + "_end0"]),
            "Invalid insertion bounds",
        )
        sites = {c for c in calls if start <= c and c + 2 <= end}
        panels.append(sites)
        methylation = fmean(calls[c] for c in sites)
        weighted = []
        covered = rna = 0
        for r in signals:
            left = max(start, int(r["native_start_1based"]) - 1)
            right = min(end, int(r["native_end_1based"]))
            if left >= right:
                continue
            if r["native_strand"] in {"+", "-"}:
                rna += 1
            else:
                weighted.append((right - left) * float(r["value"]))
                covered += right - left
        require(covered == end - start, "Incomplete accessibility coverage")
        rows.append(
            [
                graph,
                f"{start+1:,}–{end:,}",
                f"{junction:,}",
                len(sites),
                f"{methylation:.2f}",
                f"{fsum(weighted)/covered:.2f}",
                rna,
            ]
        )
    require(
        len(set.intersection(*panels)) == 13 and set.union(*panels) == set(calls),
        "Unexpected CpG membership",
    )
    publish(
        HERE,
        [
            "Graph",
            donor["contig"] + " interval",
            "Junction",
            "CpGs",
            "5mC (%)",
            "Accessible (%)",
            "RNA",
        ],
        rows,
    )


if __name__ == "__main__":
    main()
