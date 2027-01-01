"""Verify both browser lane orders and count each donor–site pair once."""
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import junction, publish, read, require


def coordinate(row):
    return row["locus"], row["sample"], row["alu_C0"], row["direct_C0"]


def display(value):
    if value == "":
        return ""
    return Decimal(str(value)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)


def main():
    checks = defaultdict(set)
    donors = defaultdict(set)
    expected = {}
    counts = defaultdict(Counter)
    for r in read(HERE / "input/sites.tsv"):
        key = coordinate(r)
        k, s = key[:2]
        require(key not in expected, "Duplicate site")
        a, b = r["first"], r["second"]
        if not b:
            require(
                a and not r["direct_C0"] and not r["delta"], "Unexpected difference at loss"
            )
            context = "loss"
        else:
            require(float(a) - float(b) == float(r["delta"]), "Inconsistent pair")
            context = "shared" if r["reference_C0"] else "gain"
            counts[k]["paired"] += 1
        counts[k][context] += 1
        counts[k]["zero"] += sum(float(x) == 0 for x in (a, b) if x)
        expected[key] = context, a, b, r["delta"]

    for pin in read(HERE / "input/pins.tsv"):
        key = coordinate(pin)
        context, a, b, delta = expected[key]
        reverse, lane = int(pin["reversed"]), int(pin["source_lane"])
        require((reverse, lane) not in checks[key], "Repeated pin")
        checks[key].add((reverse, lane))
        donors[key[0]].add(key[1])
        if reverse and delta:
            delta = -float(delta)
        observed = [
            Decimal(pin[c]) if pin[c] else "" for c in ("alu_pct", "direct_pct", "displayed_pp")
        ]
        require(
            pin["context"] == context and observed == [display(x) for x in (a, b, delta)],
            f"Browser mismatch at {key}",
        )
    require(
        checks.keys() == expected.keys()
        and all(x == {(0, 0), (0, 1), (1, 0), (1, 1)} for x in checks.values()),
        "Missing pin or lane order",
    )
    rows = []
    for k, panel in donors.items():
        rows.append(
            [
                junction(k),
                len(panel),
                *(f"{counts[k][x]:,}" for x in ("paired", "loss", "gain", "zero")),
            ]
        )
    publish(
        HERE,
        ["GRCh38 junction", "Donors", "Paired", "CG / CA", "CG over CA", "Zero scores"],
        rows,
    )


if __name__ == "__main__":
    main()
