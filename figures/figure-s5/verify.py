"""Check alignment summaries, site pairing, flanking context and within-donor differences offline."""
import csv
import json
from pathlib import Path
from collections import defaultdict
from statistics import mean, median

D = Path(__file__).resolve().parent / "input"
if not __debug__:
    raise RuntimeError("Run without Python optimization so checks are active.")


def rows(name):
    with (D / (name + ".tsv")).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


summary = json.loads((D / "summary.json").read_text())
length = summary["aligned_bp"]
mismatches = [r[0] for r in summary["mismatches0"]]
assert length == 153 and mismatches == [74]
a = set(summary["MICB_CpG_offsets0"])
b = set(summary["other_CpG_offsets0_in_query_orientation"])
sites = sorted(a & b)
assert len(sites) == 15 and b - a == {74}
hits = rows("hits")
assert len(hits) == 132 and len({h["locus"] for h in hits}) == 88
leaders = [h for h in hits if h["best_match_bp"] == "152"]
assert (
    max(int(r["best_match_bp"] or 0) for r in hits) == length - len(mismatches) == 152
)
assert len(leaders) == 2 and all(h["locus"] == summary["target"] for h in leaders)
paths = {r["path"]: r for r in rows("paired")}
assert len(paths) == 14
for name in ("identity", "annotations"):
    for r in rows(name):
        p = paths[r["path"]]
        assert (r["contig"], r["assembly"]) == (p["contig"], p["assembly"])
        if name == "identity":
            assert int(r["calls"]) == 30
        else:
            assert r["repeat"] == "AluYb8#SINE/Alu"
            assert (
                int(r["blockStart0"])
                <= int(r["start0"])
                < int(r["end0"])
                <= int(r["blockEnd0"])
            )
            for key in ("start0", "end0"):
                assert r[key] == p[r["locus"] + "_" + key]
pairs = defaultdict(dict)
for r in rows("sites"):
    p = paths[r["path"]]
    pos = int(r["MICB_node_C1"]) - 1
    assert pos in sites and pos not in pairs[r["path"]]
    assert int(r["MICB_native_C1"]) == int(p["MICB_start0"]) + 1 + pos
    assert int(r["other_native_C1"]) == int(p["other_end0"]) - 1 - pos
    pairs[r["path"]][pos] = [float(r[k + "_percent"]) for k in ("MICB", "other")]
assert len(pairs) == 14 and all(len(x) == 15 for x in pairs.values())
for row in rows("contexts"):
    w = int(row["flank_bp_each_side"])
    keep = [
        j
        for j in sites
        if w <= j <= length - 2 - w
        and not any(j - w <= m < j + 2 + w for m in mismatches)
    ]
    assert [j + 1 for j in keep] == [
        int(item) for item in row["MICB_C_positions1"].split(",")
    ]
    effects = [
        mean(x[j][1] for j in keep) - mean(x[j][0] for j in keep)
        for x in pairs.values()
    ]
    assert min(effects) > 0 and abs(mean(effects) - float(row["mean_delta_pp"])) < 1e-10
    assert sum(x[j][1] > x[j][0] for x in pairs.values() for j in keep) == int(
        row["positive_donor_CpG_pairs"]
    )
    if w == 0:
        assert (
            abs(median(effects) - summary["panels"]["all"]["median_difference_pp"])
            < 1e-10
        )
    print(
        f"{w} bp each side, {len(keep)} pairs of CpG positions, mean {mean(effects):.3f} pp, median {median(effects):.3f} pp"
    )
