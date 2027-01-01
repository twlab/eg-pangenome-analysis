"""Nested methylation comparisons shared by Figure 1d and Supplementary Table 12."""
import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import read, require
from _shared.profiles import paths

SCOPES = ("all", "within_8")
RULES = ("any", "equal", "anchored")
THRESHOLDS = tuple(f"{rule}_ge{t}" for t in (1, 5) for rule in RULES)
FIGURE_METRICS = ("all", "swap", "complete", "complete_swap", *THRESHOLDS)
METRICS = (*FIGURE_METRICS, "anchored_swap", "complete_anchored_swap")
RANGE_COLUMNS = (
    "scope",
    "metric",
    "n",
    "denominator",
    "pooled_pct",
    "positive_loci",
    "eligible_loci",
    "mean_of_locus_pct",
)


def load_calls():
    calls = defaultdict(dict)
    for r in read(HERE / "input/cpg.tsv"):
        group = calls[r["locus"], r["path"]]
        pos = int(r["offset0"])
        require(pos not in group, "Repeated CpG")
        value = Fraction(r["percent"]) if r["percent"] else None
        require(value is None or 0 <= value <= 100, "Invalid methylation percentage")
        group[pos] = value
    return calls


def classify(calls, width, lo, hi):
    """One observation. Keep the measured subset fixed across both ranges."""
    # Both bases must fit. Distinct shifts may recover exactly the same sites.
    panels = {
        k: tuple(x for x in calls if k <= x and x + 2 <= k + width) for k in range(lo, hi + 1)
    }
    require(lo <= 0 <= hi and all(panels.values()), "Invalid or empty placement")
    require(set().union(*panels.values()) == set(calls), "CpG union mismatch")
    baseline = panels[0]
    complete = None not in calls.values()
    if complete:
        means = {p: Fraction(sum(calls[x] for x in p), len(p)) for p in set(panels.values())}

    def spread(group):
        values = [means[p] for p in group]
        return max(values) - min(values)

    observations = {}
    for scope in SCOPES:
        unique = {p for k, p in panels.items() if scope == "all" or abs(k) <= 8}
        by_size = defaultdict(list)
        for p in unique:
            by_size[len(p)].append(p)
        same_count = by_size[len(baseline)]
        flags = dict(
            all=True,
            complete=complete,
            membership=len(unique) > 1,
            swap=len(unique) > len(by_size),
            anchored_swap=len(same_count) > 1,
        )
        if complete:
            any_diff = spread(unique)
            equal_diff = max(spread(group) for group in by_size.values())
            fixed_diff = max(abs(means[p] - means[baseline]) for p in same_count)
            require(0 <= fixed_diff <= equal_diff <= any_diff <= 100, "Non-nested ranges")
            flags.update(
                complete_swap=flags["swap"],
                complete_anchored_swap=flags["anchored_swap"],
                changed=any_diff >= Fraction(1, 10**9),
            )
            for rule, value in zip(RULES, (any_diff, equal_diff, fixed_diff)):
                for t in (1, 5):
                    flags[f"{rule}_ge{t}"] = value >= t
        observations[scope] = flags
    require(
        all(not v or observations["all"][k] for k, v in observations["within_8"].items()),
        "Restricted result missing from full range",
    )
    return observations, min(map(len, panels.values()))


def aggregate(bounds):
    calls = load_calls()
    require(calls.keys() == bounds.keys(), "Mismatched CpG and path keys")
    groups = {scope: defaultdict(Counter) for scope in SCOPES}
    secondary = {("min5", scope): Counter() for scope in SCOPES}
    secondary["local_complete", "within_8"] = Counter()
    for key, p in bounds.items():
        width = p.end - p.start
        events, minimum = classify(calls[key], width, p.lo, p.hi)
        for scope, flags in events.items():
            groups[scope][p.locus].update(flags)
            if flags["complete"] and minimum >= 5:
                secondary["min5", scope].update(flags)
        # Separately reassess eligibility over only the restricted site union.
        local = events["within_8"]
        if not local["complete"]:
            a, b = max(p.lo, -8), min(p.hi, 8)
            window = {x: v for x, v in calls[key].items() if a <= x and x + 2 <= b + width}
            if None not in window.values():
                local = classify(window, width, a, b)[0]["within_8"]
        if local["complete"]:
            secondary["local_complete", "within_8"].update(local)
    return groups, secondary


def summarize(groups, metrics):
    ranges, by_locus = [], []
    for scope, loci in groups.items():
        totals = sum(loci.values(), Counter())
        require(
            len(loci) == 88 and all(d["complete"] for d in loci.values()),
            "At least one complete observation required at each locus",
        )
        for locus, d in sorted(loci.items()):
            by_locus.append(dict(scope=scope, locus=locus, **{k: str(d[k]) for k in metrics}))
        for metric in metrics:
            denominator = (
                "all"
                if metric in ("all", "swap", "complete", "anchored_swap", "membership")
                else "complete"
            )
            n, m = totals[metric], totals[denominator]
            count = sum(d[metric] > 0 for d in loci.values())
            ratios = sum(Fraction(d[metric], d[denominator]) for d in loci.values())
            values = (
                scope,
                metric,
                n,
                m,
                f"{100*n/m:.3f}",
                count,
                len(loci),
                f"{100*float(ratios)/len(loci):.3f}",
            )
            ranges.append(dict(zip(RANGE_COLUMNS, map(str, values))))
    return ranges, by_locus


def figure_inputs():
    """Return Figure 1d inputs as two lists of TSV-style dictionaries."""
    groups, _ = aggregate(paths())
    return summarize(groups, FIGURE_METRICS)


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def methylation_rows(bounds, out):
    """Write numerical results and return the nine CpG rows of the display table."""
    groups, secondary = aggregate(bounds)
    ranges, by_locus = summarize(groups, (*METRICS, "membership", "changed"))
    out.mkdir(parents=True, exist_ok=True)
    write(
        out / "ranges.tsv",
        [RANGE_COLUMNS, *(r.values() for r in ranges if r["metric"] in METRICS)],
    )
    write(
        out / "by-locus.tsv",
        [
            ["scope", "locus", *METRICS],
            *([r["scope"], r["locus"], *(r[k] for k in METRICS)] for r in by_locus),
        ],
    )
    robust = [["criterion", "scope", "eligible", *THRESHOLDS]]
    for (criterion, scope), counts in secondary.items():
        robust.append([criterion, scope, counts["complete"], *(counts[k] for k in THRESHOLDS)])
    write(out / "robustness.tsv", robust)

    index = {(r["scope"], r["metric"]): r for r in ranges}
    contrasts = [
        [
            "Minimum absolute difference (pp)",
            "Comparison",
            "Eligible",
            "All shifts, n (%)",
            "Within 8 bp, n (%)",
            "Loci, all shifts",
            "Loci, within 8 bp",
        ]
    ]
    labels = [
        ("membership", "CpG membership changed"),
        ("swap", "Equal count, different CpGs"),
        ("changed", "Mean 5mC changed"),
    ]
    rules = {
        "any": ("Any pair", "Any two placements"),
        "equal": ("Equal count", "Any two placements with the same CpG count"),
        "anchored": ("Graph, equal count", "Graph vs. alternative with the graph CpG count"),
    }
    rows = []
    labels.extend((name, None) for name in THRESHOLDS)
    for metric, label in labels:
        results = [index[scope, metric] for scope in SCOPES]
        n = int(results[0]["denominator"])
        counts = [int(r["n"]) for r in results]
        cells = [f"{x:,} ({100*x/n:.1f}%)" for x in counts]
        loci = [f"{r['positive_loci']}/{r['eligible_loci']}" for r in results]
        if label is None:
            rule, threshold = metric.split("_ge")
            short, description = rules[rule]
            label = f"{short}, ≥{threshold} pp"
            contrasts.append([threshold, description, n, *cells, *loci])
        rows.append([label, f"{n:,}", *cells, loci[0]])
    write(out / "contrasts.tsv", contrasts)
    return rows
