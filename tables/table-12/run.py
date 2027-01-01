"""Recompute assay changes over every allowed cut on each autosomal path."""
from collections import defaultdict
from math import fsum
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require
from _shared.profiles import paths
from sensitivity import methylation_rows
from verify import verify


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
        "ONT accessibility changed",
        "PacBio accessibility changed",
        "Kinnex overlap changed",
    ]
    events = [[] for _ in labels]
    by_path = assays()
    bounds = paths()
    require(by_path.keys() <= bounds.keys(), "Path keys disagree")
    rows = methylation_rows(bounds, HERE / "output")
    for key, tracks in by_path.items():
        p = bounds[key]
        width = p.end - p.start
        cuts = [range(p.lo, p.hi + 1), range(max(p.lo, -8), min(p.hi, 8) + 1)]
        # Both columns use the full-range eligibility rule, even for shifts within 8 bp.
        for i, platform in enumerate(("ONT", "PacBio")):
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
            events[2].append((p.locus, full, local))
    rows.extend(summarize(name, data) for name, data in zip(labels, events))
    publish(
        HERE, ["Outcome", "Eligible", "All shifts", "Within 8 bp", "Loci, all shifts"], rows
    )
    verify(HERE / "output")


if __name__ == "__main__":
    main()
