"""Cross-check saved browser readouts against Figure 2 and S9 measurements."""
import csv
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import mean

if not __debug__:
    raise RuntimeError("Run without -O to retain the validation checks.")
HERE = Path(__file__).resolve().parent
FIG = HERE.parents[1] / "figures"


def table(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def displayed(value):
    rounded = Decimal(str(value)).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)
    if not rounded:
        return "0 pp"
    return format(rounded, "+f").rstrip("0").rstrip(".") + " pp"


def key(row):
    return row["sample"], row["graph_cpg"]


def expected():
    for r in table(FIG / "figure-2/input/pairs.tsv"):
        if r["locus"] == "chr5:3995080":
            yield key(r), ("original", r["reference_C0"], r["first_C0"], r["second_C0"],
                           r["first"], r["second"])
    for r in table(FIG / "figure-s9/input/sites.tsv"):
        yield key(r), ("additional", r["reference_C0"], r["inserted_C0"], r["direct_C0"],
                       r["inserted_pct"], r["direct_pct"])


source = dict(expected())
assert len(source) == 766
loss = {key(r) for r in table(FIG / "figure-s9/input/unpaired.tsv")
        if r["first_bases"] == "CG" and r["second_bases"] == "CA"}
assert len(loss) == 2
observed = table(HERE / "input/replay.tsv")
assert len(observed) == 768
donors = defaultdict(dict)
for row in observed:
    sample, dyad = key(row)
    cohort = row["cohort"]
    offset = int(row["offset_bp"])
    differences = donors[cohort, sample]
    assert offset not in differences
    if key(row) in loss:
        loss.remove(key(row))
        assert cohort == "additional" and offset == -21
        assert row["inserted_pct"] and not any(row[k] for k in
               ("direct_C1", "direct_pct", "difference_pp"))
        assert row["inserted_first"] == row["direct_first"] == "CpG loss"
        continue
    group, ref, first, second, a, b = source.pop(key(row))
    assert group == cohort
    assert [int(row[k]) for k in ("ref_C1", "inserted_C1", "direct_C1")] == [
        int(n) + 1 for n in (ref, first, second)]
    assert (float(row["inserted_pct"]), float(row["direct_pct"])) == (float(a), float(b))
    delta = float(a) - float(b)
    assert delta == float(row["difference_pp"])
    assert (row["inserted_first"], row["direct_first"]) == (displayed(delta), displayed(-delta))
    differences[offset] = delta
assert not source and not loss
assert len(donors) == 96
out = HERE / "output"
out.mkdir(exist_ok=True)
with (out / "donors.tsv").open("w", encoding="utf8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["cohort", "sample", "pairs", "all_pp", "omit_minus5_pp"])
    for group, count, pairs in [("original", 80, 640), ("additional", 16, 126)]:
        full, reduced = [], []
        total = 0
        for (cohort, sample), sites in sorted(donors.items()):
            if group != cohort:
                continue
            assert len(sites) in (7, 8) and -5 in sites
            full.append(mean(sites.values()))
            reduced.append(mean(v for k, v in sites.items() if k != -5))
            total += len(sites)
            writer.writerow([group, sample, len(sites), full[-1], reduced[-1]])
        assert len(full) == count and total == pairs
        print(f"{group}: {count} donors, {pairs} pairs, all {mean(full):+.2f} pp, "
              f"omit -5 {mean(reduced):+.2f} pp")
print("Verified 766 pairs in both lane orders and two CpG losses.")
