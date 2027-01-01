"""Check recorded measurements, then pivot the manual workflow observations."""
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require


def check_records():
    # The three workflows use the same Alu cases. Only matched sites have deltas.
    probes = list(read(HERE / "input/probes.tsv"))
    require(
        len({(p["donor"], p["probe"]) for p in probes}) == len(probes) == 6,
        "Expected six distinct probes",
    )
    for p in probes:
        text = p["reopened_EG3_summary"]
        if p["direct_pct"]:
            d = float(p["alu_pct"]) - float(p["direct_pct"])
            require(
                d == float(p["delta_pp"])
                and text.endswith(f"{d:+.2f}".rstrip("0").rstrip(".") + " pp"),
                "EG3 probe difference mismatch",
            )
        else:
            expected = "CpG loss" if p["direct_bases"] == "CA" else "No matching pair"
            require(
                not p["delta_pp"] and text.endswith(expected), "Unexpected EG3 unpaired readout"
            )
    pairs = Counter()
    records = {}
    for r in read(HERE / "input/jbrowse.tsv"):
        sample = r["sample"]
        key = sample, r["alu_local_C1"]
        require(key not in records, "Duplicate JBrowse site")
        records[key] = r
        if r["status"] == "paired":
            pairs[sample] += 1
            require(
                float(r["alu_5mC"]) - float(r["direct_5mC"]) == float(r["delta_pp"]),
                "JBrowse external difference mismatch",
            )
        else:
            require(
                r["status"] in {"inserted", "loss"} and not r["delta_pp"],
                "Invalid unpaired site",
            )
    graph = list(read(HERE / "input/graphoscope.tsv"))
    require(
        pairs == {r["sample"]: int(r["paired_CpGs"]) for r in graph}
        and sum(pairs.values()) == 49,
        "Graphoscope and JBrowse pair counts differ",
    )
    for g in graph:
        r = records[g["sample"], g["Alu_C1"]]
        require(
            g["direct_C1"] == r["direct_local_C1"] and g["direct_dyad"] == r["direct_bases"],
            "Local coordinate or dyad mismatch",
        )
        for a, b in [
            ("Alu_pct", "alu_5mC"),
            ("direct_pct", "direct_5mC"),
            ("delta_pp", "delta_pp"),
        ]:
            require(
                (not g[a] and not r[b]) or abs(float(g[a]) - float(r[b])) <= 1e-6,
                "Probe value mismatch",
            )
    assays = Counter()
    for r in read(HERE / "input/micb.tsv"):
        assays[r["assay"]] += int(r["intervals"])
    require(
        assays["fiber"] == 4366 and assays["plus"] + assays["minus"] == 187,
        "MICB interval totals differ",
    )


def main():
    check_records()
    browsers = ["WashU (EG3)", "JBrowse 2", "Graphoscope", "UCSD PGB"]
    tasks = {}
    for r in read(HERE / "input/observations.tsv"):
        row = tasks.setdefault(r["task"], {})
        name = r["browser"]
        require(
            name in browsers and name not in row and r["observation"], "Invalid workflow record"
        )
        row[name] = r["observation"]
    rows = [[task, *(data[b] for b in browsers)] for task, data in tasks.items()]
    publish(HERE, ["Task", *browsers], rows)


if __name__ == "__main__":
    main()
