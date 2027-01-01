"""Audit the archived SVA link results from the public Figure S6 and Table 12 data."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
import hashlib
from itertools import product
import json
from pathlib import Path
import struct
import subprocess


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIG = ROOT / "figures/figure-s6/input"
LOCUS = "chr20:5287770"
ORDERS = ("AB", "BA")
CUT = 880  # Zero-based start of the extra node on B, from the graph alignment.
WIDTH = 40
PAIRS = 57 * 42


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def paired(offset, cut):
    """Position on B after inserting 40 bases before position cut on A."""
    if offset + 1 < cut:
        return offset
    if offset >= cut:
        return offset + WIDTH
    return None  # The gap splits C from G.


def expected_sites():
    a, b = read(FIG / "groups.tsv")
    gaps = json.loads((FIG / "placements.json").read_text())
    starts = gaps["gap_starts_on_B"]
    check(gaps["change_bp"] == WIDTH and CUT in starts and len(set(starts)) == len(starts) == 27,
          "Unexpected gap set")
    keys = {}
    for arm, row, length in (("A", a, 1580), ("B", b, 1620)):
        check(row["locus"] == LOCUS and int(row["length"]) == length, "Wrong insertion")
        offsets = list(map(int, row["offsets0"].split(",")))
        keys[arm] = dict(zip(offsets, row["keys"].split(","), strict=True))
        check(len(keys[arm]) == len(set(keys[arm].values())) == 82, "Missing or duplicate key")
    # Derive expected partners from the extra node, independently of the saved linker output.
    ab = {x: paired(x, CUT) for x in keys["A"]}
    check(set(ab.values()) == set(keys["B"]) and all(keys["A"][x] == keys["B"][y]
          for x, y in ab.items()), "Graph keys disagree with the 40-base shift")
    extra = gaps["B_only"]
    node, = gaps["node"]
    for y in extra:
        check(CUT <= y < CUT + WIDTH - 1, "CpG outside the extra node")
        keys["B"][y] = f"{node}:{y-CUT+1}/{node}:{y-CUT+2}"
    for arm, row in zip("AB", (a, b)):
        keys[arm] = dict(sorted(keys[arm].items()))
        check(list(keys[arm]) == list(map(int, row["cpg_offsets0"].split(","))), "Site set mismatch")
    sites = [["short_C0", "long_C0", "change_bp", "graph_key", "same_offset_on_long",
              "matching_gaps", "eligible_gaps", "per_order_and_source"]]
    for x, y in ab.items():
        naive = "correct" if x == y else "wrong_CpG" if x in keys["B"] else "no_CpG"
        n = sum(paired(x, cut) == y for cut in starts)
        sites.append([x, y, y - x, keys["A"][x], naive, n, len(starts), PAIRS])
    check(Counter(r[4] for r in sites[1:]) == {"correct": 37, "wrong_CpG": 6, "no_CpG": 39},
          "Unexpected same-offset comparison")
    for y in extra:
        sites.append(["", y, "", keys["B"][y], "", "", "", PAIRS])
    return keys, {"A": ab, "B": {y: x for x, y in ab.items()}}, sites


def check_observed(rows, keys, partners):
    """Require exactly one uniform outcome for every order, source and site."""
    expected = {(order, arm, x) for order in ORDERS for arm in order for x in keys[arm]}
    counts = Counter()
    for row in rows:
        order, arm, x = key = (row["order"], row["source"], int(row["offset0"]))
        check(key in expected, f"Unexpected or repeated source {key}")
        expected.remove(key)
        check(row["source_key"] == keys[arm][x] and int(row["count"]) == PAIRS,
              f"Source key or count mismatch at {key}")
        y = partners[arm].get(x)
        observed = (row["observed_partner_offset0"], row["partner_key"], row["partner_context"])
        if y is None:
            check(observed == ("", "", ""), f"False link at {key}")
            group = "long_only"
        else:
            check(observed[0] != "", f"Withheld a shared site at {key}")
            check(observed == (str(y), keys[arm][x], "native"), f"Wrong partner at {key}")
            group = "same_offset" if y == x else "shift_40"
        counts[order, arm, group] += 1
    check(not expected, f"Missing {len(expected)} sources")
    summary = [["order", "source", "class", "sites", "selections", "correct", "wrong",
                "withheld", "true_absence", "false_link"]]
    for (order, arm, group), n in sorted(counts.items()):
        total = n * PAIRS
        absent = total if group == "long_only" else 0
        summary.append([order, arm, group, n, total, total - absent, 0, 0, absent, 0])
    return summary


def load_profiles(keys):
    # Preserve within-arm order for the archived event digest.
    profiles = {"A": {}, "B": {}}
    for r in read(ROOT / "tables/_shared/input/paths.tsv"):
        if r["locus"] != LOCUS:
            continue
        arm = {"primary": "A", "other": "B"}[r["arm"]]
        start = int(r["start0"])
        check(int(r["end0"]) - start == (1580 if arm == "A" else 1620), "Invalid interval")
        profiles[arm][r["path"]] = {"start": start, "values": {}}
    check([len(p) for p in profiles.values()] == [57, 42] and
          len({name.split("#")[0] for p in profiles.values() for name in p}) == 99, "Donor set mismatch")
    lanes = {label: lane for group in profiles.values() for label, lane in group.items()}
    for r in read(ROOT / "tables/table-12/input/cpg.tsv"):
        if r["locus"] == LOCUS:
            values = lanes[r["path"]]["values"]
            x, v = int(r["offset0"]), float(r["percent"])
            check(x not in values and 0 <= v <= 100, "Duplicate or invalid measurement")
            values[x] = v
    for arm, group in profiles.items():
        for lane in group.values():
            check(lane["values"].keys() == keys[arm].keys(), "Missing or extra scores")
    return profiles


@lru_cache(None)
def binary(v):
    return struct.pack(">d", v).hex()


@lru_cache(None)
def display(delta):
    # Match the browser's locale rounding, using the shortest binary64 decimal.
    v = Decimal(str(delta)).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)
    return "0 pp" if not v else f"{v:+.2f}".rstrip("0").rstrip(".") + " pp"


def check_readouts(profiles, keys, partners, recorded):
    digest = hashlib.sha256()
    counts = Counter()
    for a, b in product(profiles["A"], profiles["B"]):
        labels = {"A": a, "B": b}
        for order in ORDERS:
            for arm in order:
                other = "B" if arm == "A" else "A"
                label, target = labels[arm], labels[other]
                source, dest = profiles[arm][label], profiles[other][target]
                for x, key in keys[arm].items():
                    y = partners[arm].get(x)
                    v = source["values"][x]
                    row = [order, arm, label, target, str(source["start"]+x+1), key, binary(v)]
                    counts["pins"] += 1
                    if y is None:
                        row.extend(["", "", "", ""])
                        counts["unmatched"] += 1
                    else:
                        w = dest["values"][y]
                        delta = display(v - w if arm == order[0] else w - v)
                        row.extend([str(dest["start"]+y+1), keys[other][y], binary(w), delta])
                        counts["matched"] += 1
                        counts["same" if x == y else "shifted"] += 1
                        counts["pairedZero"] += int(v == 0 or w == 0)
                    digest.update(("\t".join(row) + "\n").encode())
    counts.update(other=0, numeric=counts["matched"], missing=counts["unmatched"])
    check(all(recorded[k] == v for k, v in counts.items()), "Replay totals disagree")
    check(digest.hexdigest() == recorded["digest"], "Native readout digest mismatch")
    print(f"{counts['pins']:,} selections verified, {counts['matched']:,} linked, "
          f"{counts['unmatched']:,} without a partner.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eg3", type=Path, help="Also run the pinned EG3 linker from this checkout")
    args = parser.parse_args()
    keys, partners, sites = expected_sites()
    summary = check_observed(read(HERE / "input/observed.tsv"), keys, partners)
    profiles = load_profiles(keys)
    recorded = json.loads((HERE / "input/run.json").read_text())
    check_readouts(profiles, keys, partners, recorded)
    if args.eg3:
        subprocess.run(["node", str(HERE / "linker.mjs"), str(args.eg3.resolve())],
                       input=json.dumps(dict(keys=keys, profiles=profiles, digest=recorded["digest"])),
                       text=True, check=True)
    out = HERE / "output"
    out.mkdir(exist_ok=True)
    for name, rows in (("sites", sites), ("summary", summary)):
        with (out / f"{name}.tsv").open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    main()
