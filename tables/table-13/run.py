"""Refit complete original profiles after restricting to invariant graph CpGs."""
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require
from _shared.profiles import groups, reduction, check_score


def main():
    samples = groups()
    reference = {
        (r["locus"], r["test"], r["shifts"]): r for r in read(HERE / "input/scores.tsv")
    }
    rows = []
    for test, label in (("within", "Within path"), ("transfer", "Across lengths")):
        within = test == "within"
        loci = sorted(
            k
            for k, panel, arm in samples
            if panel == "initial" and arm == ("primary" if within else "other")
        )
        for shifts, tag, cap in [("all", "All", None), ("up_to_8_bp", "≤8 bp", 8)]:
            paired, affected = [], []
            for locus in loci:
                a = samples[locus, "initial", "primary"]
                b = a if within else samples[locus, "initial", "other"]
                paths = a if within else a + b
                keys = list(a[0].values)
                stable = [k for k in keys if all(p.stable(k, cap) for p in paths)]
                before = reduction(a, b, keys, within)
                after = reduction(a, b, stable, within)
                ref = reference.pop((locus, test, shifts))
                require(
                    len(keys) == int(ref["original_sites"])
                    and len(stable) == int(ref["stable_sites"]),
                    f"Site count mismatch at {locus}",
                )
                check_score(before, ref["original_score"], locus)
                check_score(after, ref["stable_score"], locus)
                if after is not None:
                    paired.append((before, after))
                    if len(stable) < len(keys):
                        affected.append((before, after))
            for desc, eligible, subset in [
                (label, len(loci), paired),
                ("Sites removed", "—", affected),
            ]:
                columns = list(zip(*subset))
                positives = " → ".join(str(sum(x > 0 for x in col)) for col in columns)
                medians = " → ".join(f"{100*median(col):.2f}" for col in columns)
                rows.append([desc, tag, eligible, len(subset), positives, medians])
    require(not reference, "Unmatched profile comparisons")
    publish(HERE, ["Test", "Shifts", "Eligible", "Retained", "Lower error", "Median (%)"], rows)


if __name__ == "__main__":
    main()
