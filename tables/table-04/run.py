"""Compare ONT and PacBio accessibility on exactly the same native intervals."""
from collections import Counter
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require


def main():
    data = [
        r for r in read(HERE / "input/paired.tsv") if r["panel"] in {"initial", "additional"}
    ]
    keys = {(r["locus"], r["path"]) for r in data}
    require(
        len(keys) == len(data) and all(k != "chr6:31498631" for k, _ in keys),
        "Duplicate or MICB interval",
    )
    rows = []
    for panel in ("initial", "additional", "pooled"):
        counts = Counter()
        all_pairs, positive = [], []
        for r in data:
            if panel != "pooled" and r["panel"] != panel:
                continue
            a, b = float(r["ONT"]), float(r["PacBio"])
            require(0 <= a <= 100 and 0 <= b <= 100, "Invalid accessibility")
            counts[a > 0, b > 0] += 1
            all_pairs.append(abs(a - b))
            if a > 0 or b > 0:
                positive.append(abs(a - b))
        categories = [(False, False), (True, False), (False, True), (True, True)]
        rows.append(
            [
                panel.title(),
                len(all_pairs),
                *(counts[c] for c in categories),
                f"{median(all_pairs):.2f}",
                f"{median(positive):.2f}",
            ]
        )
    publish(HERE, ["Panel", "Pairs", "Zero", "ONT", "PB", "Both", "All", "Nonzero"], rows)


if __name__ == "__main__":
    main()
