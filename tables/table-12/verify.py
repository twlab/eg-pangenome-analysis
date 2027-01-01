"""Independent event sweep and integer checks for the fixed-count analysis."""
import csv
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 10**16  # finest precision of the archived decimal percentages


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(name):
    base = HERE.parent / "_shared" if name == "paths" else HERE
    with (base / "input" / (name + ".tsv")).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def events(points, width, lo, hi):
    # A CpG at x contributes to shifts x+2-width through x, inclusive.
    # A bit identifies each CpG. Its presence is independent of measurement.
    changes = defaultdict(list)
    for bit, (x, value) in enumerate(points):
        first = max(x + 2 - width, lo)
        last = min(x, hi)
        check(first <= last, "Unexpected site outside all intervals")
        changes[first].append((1 << bit, 1, value))
        changes[last + 1].append((1 << bit, -1, value))
    mask = count = total = missing = 0
    states = {}
    for shift in range(lo, hi + 1):
        for bit, sign, value in changes.get(shift, ()):
            mask ^= bit
            count += sign
            if value is None:
                missing += sign
            else:
                total += sign * value
        check(count > 0, "No CpGs in a placement")
        states[shift] = (mask, count, total, missing)
    return states


def enumerate_pairs(states, baseline):
    # Repeated states have the same site identities, scores and count.
    different = set(states.values())
    complete = all(missing == 0 for _, _, _, missing in different)
    flags = Counter(all=1, complete=int(complete), membership=int(len(different) > 1))
    for (m, n, x, _), (p, q, y, _) in combinations(different, 2):
        same = n == q
        anchored = same and baseline in (m, p)
        if same:
            flags["swap"] = 1
            flags["complete_swap"] = int(complete)
        if anchored:
            flags["anchored_swap"] = 1
            flags["complete_anchored_swap"] = int(complete)
        if complete:
            if abs(q * x - n * y) * 10**9 >= SCALE * n * q:
                flags["changed"] = 1
            for t in (1, 5):
                if abs(q * x - n * y) >= t * SCALE * n * q:
                    flags[f"any_ge{t}"] = 1
                    if same:
                        flags[f"equal_ge{t}"] = 1
                    if anchored:
                        flags[f"anchored_ge{t}"] = 1
    return flags


def recompute():
    points = defaultdict(list)
    for row in rows("cpg"):
        score = row["percent"]
        value = None
        if score:
            v = Decimal(score) * SCALE
            check(v == int(v), "Insufficient decimal precision")
            value = int(v)
        points[row["locus"], row["path"]].append((int(row["offset0"]), value))

    grouped, restricted = defaultdict(Counter), defaultdict(Counter)
    for row in rows("paths"):
        locus = row["locus"]
        coords = points.pop((locus, row["path"]))
        all_states = events(
            coords,
            int(row["end0"]) - int(row["start0"]),
            int(row["lo"]),
            int(row["hi"]),
        )
        local_states = {k: s for k, s in all_states.items() if -8 <= k <= 8}
        full = enumerate_pairs(all_states, all_states[0][0])
        local = enumerate_pairs(local_states, local_states[0][0])
        if local["complete"]:
            restricted["local_complete", "within_8"].update(local)
        if not full["complete"]:
            local = Counter(
                all=1,
                membership=local["membership"],
                swap=local["swap"],
                anchored_swap=local["anchored_swap"],
            )
        grouped["all", locus].update(full)
        grouped["within_8", locus].update(local)
        if full["complete"] and min(s[1] for s in all_states.values()) >= 5:
            restricted["min5", "all"].update(full)
            restricted["min5", "within_8"].update(local)
    check(not points and len(grouped) == 176, "Mismatched inputs")
    return grouped, restricted


def compare(path, expected, expected_keys):
    with path.open(encoding="utf-8") as stream:
        reader = csv.reader(stream, delimiter="\t")
        keys = next(reader)[2:]
        check(keys == expected_keys, "Unexpected columns in " + path.name)
        for a, b, *values in reader:
            actual = expected.pop((a, b))
            check(len(values) == len(keys), "Malformed row")
            for k, v in zip(keys, values):
                check(int(v) == actual["complete" if k == "eligible" else k], (a, b, k, v))
    check(not expected, "Missing output rows in " + path.name)


def check_aggregate(out, grouped, metrics):
    totals = {}
    with (out / "ranges.tsv").open(encoding="utf-8") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            key, name = r["scope"], r["metric"]
            check(name in metrics and (key, name) not in totals, "Invalid or repeated metric")
            obs = [g for (scope, _), g in grouped.items() if scope == key]
            d = "all" if name in ("swap", "anchored_swap", "all", "complete") else "complete"
            n, m = sum(g[name] for g in obs), sum(g[d] for g in obs)
            loci = sum(g[name] > 0 for g in obs)
            ratio = sum(Decimal(g[name]) / g[d] for g in obs) / len(obs)
            check(int(r["denominator"]) == m and int(r["n"]) == n, r)
            check(
                int(r["positive_loci"]) == loci and int(r["eligible_loci"]) == len(obs) == 88,
                r,
            )
            check(r["mean_of_locus_pct"] == f"{100*ratio:.3f}", r)
            check(r["pooled_pct"] == f"{100*Decimal(n)/m:.3f}", r)
            totals[key, name] = (n, m, loci)
    check(len(totals) == 24, "Expected twelve outcomes for each scope")
    with (out / "contrasts.tsv").open(encoding="utf-8") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))[1:]
    check(len(rows) == 6, "Expected six comparison rows")
    for i, row in enumerate(rows):
        threshold = (1, 5)[i // 3]
        rule = ("any", "equal", "anchored")[i % 3]
        check(row[0] == str(threshold) and row[2] == "3833", row)
        for j, key in enumerate(("all", "within_8")):
            n, m, loci = totals[key, f"{rule}_ge{threshold}"]
            check(row[j + 3] == f"{n:,} ({100*Decimal(n)/m:.1f}%)", row)
            check(row[j + 5] == f"{loci}/88", row)
    # Recreate the nine display rows independently from the event sweep.
    with (out / "table.tsv").open(encoding="utf-8") as stream:
        display = list(csv.reader(stream, delimiter="\t"))[1:10]
    check(len(display) == 9, "Expected nine CpG outcomes")
    names = ["membership", "swap", "changed"] + [name for name in metrics if "_ge" in name]
    for i, name in enumerate(names):
        denominator = "all" if i < 2 else "complete"
        for j, scope in enumerate(("all", "within_8")):
            data = [g for (s, _), g in grouped.items() if s == scope]
            n = sum(g[name] for g in data)
            d = sum(g[denominator] for g in data)
            check(display[i][1] == f"{d:,}", name)
            check(display[i][2 + j] == f"{n:,} ({100*Decimal(n)/d:.1f}%)", name)
            if j == 0:
                check(display[i][-1] == f"{sum(g[name] > 0 for g in data)}/88", name)
    print("All 24 pooled and equally weighted summaries and nine CpG table rows agree.")


def verify(out):
    grouped, robust = recompute()
    thresholds = [
        f"{rule}_ge{threshold}" for threshold in (1, 5) for rule in ("any", "equal", "anchored")
    ]
    metrics = [
        "all",
        "swap",
        "complete",
        "complete_swap",
        *thresholds,
        "anchored_swap",
        "complete_anchored_swap",
    ]
    check_aggregate(out, grouped, metrics)
    compare(out / "by-locus.tsv", grouped, metrics)
    compare(out / "robustness.tsv", robust, ["eligible", *thresholds])
    print("Event sweep matched all 176 locus/range rows and 3 sensitivity rows.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) == 2 else HERE / "output")
