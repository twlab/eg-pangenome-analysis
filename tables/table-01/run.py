"""Fit cross-length profiles under the four sample selection rules."""
from pathlib import Path
from statistics import median, quantiles
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require
from _shared.profiles import groups, reduction, check_score


def percent(x):
    return f"{100*x:.1f}%"


def main():
    samples = groups()
    labels = {
        "original": "Initial A and B",
        "refit_A": "New A, initial B",
        "fresh_both": "New A and B",
        "pooled": "Pooled A and B",
    }
    values = {field: [] for field in labels}
    loci = {k for k, panel, arm in samples if panel == "initial" and arm == "other"}
    for row in read(HERE / "input/comparisons.tsv"):
        k = row["locus"]
        loci.remove(k)
        a, b = (samples[k, "initial", arm] for arm in ("primary", "other"))
        c, d = (samples[k, "additional", arm] for arm in ("primary", "other"))
        scores = {}
        for field, (train, test) in zip(labels, [(a, b), (c, b), (c, d), (a + c, b + d)]):
            scores[field] = reduction(train, test, list(a[0].values))
            check_score(scores[field], row[field], k)
            if scores[field] is not None:
                values[field].append((scores[field], scores["original"]))
    require(not loci, "Unlisted two-length loci")
    rows = []
    for field, label in labels.items():
        scores, initial = zip(*values[field])
        low, mid, high = quantiles(scores, n=4, method="inclusive")
        rows.append(
            [
                label,
                f"{sum(v>0 for v in scores)} / {len(scores)}",
                percent(mid),
                f"{percent(low)}–{percent(high)}",
                percent(median(initial)),
            ]
        )
    publish(
        HERE, ["Sample sets", "Lower error", "Median", "Middle 50%", "Initial median"], rows
    )


if __name__ == "__main__":
    main()
