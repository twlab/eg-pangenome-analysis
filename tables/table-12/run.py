"""Recompute assay changes over every allowed cut on each autosomal path."""
from collections import defaultdict
from math import fsum
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require
from _shared.profiles import paths


def methylation(calls, width, shifts):
    # Represent each site by its offset, including when it has no measurement.
    sets = {tuple(x for x in calls if k <= x and x + 2 <= k + width) for k in shifts}
    require(all(sets), "Empty CpG panel")
    changed = len(sets) > 1
    swap = len({len(s) for s in sets}) < len(sets)
    if None in calls.values():
        return changed, swap
    means = [fsum(calls[x] for x in panel) / len(panel) for panel in sets]
    spread = max(means) - min(means)
    return changed, swap, spread >= 1e-9, spread >= 1, spread >= 5


def accessibility(segments, width, shifts):
    values = []
    for k in shifts:
        spans = [
            (min(b, k + width) - max(a, k), v)
            for a, b, v in segments
            if a < k + width and b > k
        ]
        if sum(n for n, _ in spans) != width:
            return None
        values.append(fsum(n * v for n, v in spans) / width)
    return max(values) - min(values) > 1e-10


def overlap(segments, width, shifts):
    states = {any(a < k + width and b > k for a, b, _ in segments) for k in shifts}
    return len(states) > 1


def assays():
    intervals = defaultdict(list)
    for r in read(HERE / "input/segments.tsv"):
        v = r["accessible_percent"]
        intervals[r["id"]].append(
            (int(r["start_offset0"]), int(r["end_offset0"]), float(v) if v else None)
        )
    by_path = defaultdict(dict)
    for r in read(HERE / "input/queries.tsv"):
        data = by_path[r["locus"], r["path"]]
        require(r["assay"] not in data, "Duplicate assay")
        data[r["assay"]] = intervals.pop(r["id"], [])
    require(not intervals, "Unknown assay query")
    return by_path


def summarize(name, events):
    n = len(events)
    changed = [k for k, full, _ in events if full]
    near = sum(local for _, _, local in events)
    loci = {k for k, _, _ in events}

    def pct(x):
        return f"{x:,} ({100*x/n:.1f}%)"

    return [name, f"{n:,}", pct(len(changed)), pct(near), f"{len(set(changed))}/{len(loci)}"]


def main():
    labels = [
        "CpG membership changed",
        "Equal count, different CpGs",
        "Mean 5mC changed",
        "5mC range ≥1 pp",
        "5mC range ≥5 pp",
        "ONT accessibility changed",
        "PacBio accessibility changed",
        "Kinnex overlap changed",
    ]
    events = [[] for _ in labels]
    calls = defaultdict(dict)
    for r in read(HERE / "input/cpg.tsv"):
        group = calls[r["locus"], r["path"]]
        pos = int(r["offset0"])
        require(pos not in group, "Repeated CpG")
        group[pos] = float(r["percent"]) if r["percent"] else None
    by_path = assays()
    bounds = paths()
    require(
        calls.keys() == bounds.keys() and by_path.keys() <= bounds.keys(), "Path keys disagree"
    )
    for key, p in bounds.items():
        width = p.end - p.start
        cuts = [range(p.lo, p.hi + 1), range(max(p.lo, -8), min(p.hi, 8) + 1)]
        # Both columns use the full-range eligibility rule, even for shifts within 8 bp.
        results = [methylation(calls[key], width, shifts) for shifts in cuts]
        for i, (full, local) in enumerate(zip(*results)):
            events[i].append((p.locus, full, local))
        tracks = by_path[key]
        for i, platform in enumerate(("ONT", "PacBio"), 5):
            if platform in tracks:
                full, local = (
                    accessibility(tracks[platform], width, shifts) for shifts in cuts
                )
                if full is not None:
                    require(local is not None, "Inconsistent coverage")
                    events[i].append((p.locus, full, local))
        if "plus" in tracks or "minus" in tracks:
            records = tracks["plus"] + tracks["minus"]
            full, local = (overlap(records, width, shifts) for shifts in cuts)
            events[7].append((p.locus, full, local))
    rows = [summarize(name, data) for name, data in zip(labels, events)]
    publish(
        HERE, ["Outcome", "Eligible", "All shifts", "Within 8 bp", "Loci, all shifts"], rows
    )


if __name__ == "__main__":
    main()
