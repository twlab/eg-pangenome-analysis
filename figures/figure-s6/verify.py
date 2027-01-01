"""Check the candidate SVA gap placements and centered errors from native CpG values offline."""
import csv
import json
from pathlib import Path
from collections import defaultdict
from statistics import mean

D = Path(__file__).resolve().parent / "input"
if not __debug__:
    raise RuntimeError("Run without Python optimization so checks are active.")


def rows(name):
    with (D / (name + ".tsv")).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


a, b = rows("groups")
assert [int(r["length"]) for r in (a, b)] == [1580, 1620]
sites = rows("sites")
assert [r["key"] for r in sites] == a["keys"].split(",") == b["keys"].split(",")
offsets = [(int(r["offsetA0"]), int(r["offsetB0"])) for r in sites]
assert len(offsets) == 82 and offsets == list(
    zip(*[map(int, r["offsets0"].split(",")) for r in (a, b)])
)
placements = json.loads((D / "placements.json").read_text())
for i, group in enumerate((a, b)):
    cpgs = set(map(int, group["cpg_offsets0"].split(",")))
    shared = {o[i] for o in offsets}
    assert shared <= cpgs and sorted(cpgs - shared) == (
        [] if i == 0 else placements["B_only"]
    )
# The input lists all sequence-equivalent gap starts. Test each against the graph mapping.
gaps = placements["gap_starts_on_B"]
assert len(set(gaps)) == len(gaps) == 27 and placements["change_bp"] == 40


# A gap between C and G also breaks the mapping of the entire CpG.
def unchanged(p, q, j):
    return (p + 1 < j and p == q) or (p >= j and p + 40 == q)


consistent = [j for j in gaps if all(unchanged(p, q, j) for p, q in offsets)]
affected = [p for p, q in offsets if any(not unchanged(p, q, j) for j in gaps)]
assert len(consistent) == 18 and consistent == placements["graph_consistent_gaps"]
assert affected == [857, 861]
subsets = {
    "all": [True] * 82,
    "inside_SVA_E": [r["inside_repeat"] == "1" for r in sites],
    "stable_in_repeat": [
        r["inside_repeat"] == "1" and int(r["offsetA0"]) not in affected for r in sites
    ],
    "stable_in_repeat_no_trough": [
        r["inside_repeat"] == "1" and int(r["offsetA0"]) not in affected + [232]
        for r in sites
    ],
    "shifted_inside": [
        r["inside_repeat"] == "1" and int(r["delta"]) == 40 for r in sites
    ],
}
values = defaultdict(lambda: defaultdict(dict))
for panel, source in [("initial", "matched-cells"), ("additional", "additional-cells")]:
    for r in rows(source):
        values[panel, r["arm"]][r["path"]][r["graph_cpg"]] = float(r["percent"])
for record in rows("sensitivity"):
    panel, subset = record["panel"], record["subset"]
    keys = [s["key"] for s, ok in zip(sites, subsets[subset]) if ok]
    assert len(keys) == int(record["sites"])

    def centered(row):
        avg = mean(row[k] for k in keys)
        return [row[k] - avg for k in keys]

    train, test = (
        [centered(row) for row in values[panel, arm].values()]
        for arm in ("primary", "other")
    )
    assert len(train) == int(record["nA"]) and len(test) == int(record["nB"])
    template = [mean(v) for v in zip(*train)]
    residual = sum((v - u) ** 2 for row in test for v, u in zip(row, template))
    baseline = sum(v**2 for row in test for v in row)
    reduction = 100 * (1 - residual / baseline)
    assert abs(reduction - float(record["error_reduction_pct"])) < 1e-10
    print(f"{panel} {subset} ({len(keys)} sites) {reduction:.2f}%")
