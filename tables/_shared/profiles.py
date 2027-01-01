"""Matched CpG profiles for Tables 1, 3 and 13, with fixed insertion bounds."""

from collections import defaultdict
from dataclasses import dataclass, field
from math import fsum
from statistics import fmean

from . import INPUT, read, require


@dataclass
class Profile:
    panel: str
    locus: str
    path: str
    arm: str
    start: int
    end: int
    lo: int
    hi: int
    offsets: dict = field(default_factory=dict)
    values: dict = field(default_factory=dict)
    statuses: list = field(default_factory=list)

    def stable(self, key, cap):
        """Both bases must fit between the latest start and earliest end."""
        left, right = self.hi, self.end - self.start + self.lo
        if cap is not None:
            left = min(left, cap)
            right = max(right, self.end - self.start - cap)
        return left <= self.offsets[key] and self.offsets[key] + 2 <= right


def paths():
    result = {}
    used = set()
    for row in read(INPUT / "paths.tsv"):
        p = Profile(
            *(row[k] for k in ("panel", "locus", "path", "arm")),
            *(int(row[k]) for k in ("start0", "end0", "lo", "hi")),
        )
        donor = p.locus, p.path.split("#")[0]
        require(
            donor not in used and p.lo <= 0 <= p.hi and p.start < p.end,
            f"Invalid or repeated donor at {donor}",
        )
        used.add(donor)
        result[p.locus, p.path] = p
    return result


def profiles():
    result = paths()
    ordered_keys = {}
    for row in read(INPUT / "matched.tsv"):
        p = result[row["locus"], row["path"]]
        key, status, raw = row["graph_cpg"], row["status"], row["percent"]
        offset = int(row["position1"]) - 1 - p.start
        require(
            key not in p.offsets and 0 <= offset <= p.end - p.start - 2,
            f"Invalid CpG {key} in {p.locus}, {p.path}",
        )
        p.offsets[key] = offset
        p.statuses.append(status)
        if status == "measured":
            x = float(raw)
            require(0 <= x <= 100, "Invalid methylation percentage")
            p.values[key] = x
        else:
            require(not raw and status in {"missing", "unavailable"}, "Invalid missing call")
    for p in result.values():
        keys = tuple(p.offsets)
        require(
            len(keys) >= 5 and ordered_keys.setdefault(p.locus, keys) == keys,
            f"Matched CpGs differ at {p.locus}",
        )
    return result.values()


def groups():
    by_arm = defaultdict(list)
    for p in profiles():
        if len(p.offsets) == len(p.values):
            by_arm[p.locus, p.panel, p.arm].append(p)
    return by_arm


def reduction(train, test, keys, within=False):
    """Relative squared error reduction after centering each donor profile."""
    if min(len(train), len(test)) < 6 or len(keys) < 5:
        return None

    def center(profile):
        data = [profile.values[k] for k in keys]
        mean = fmean(data)
        return [v - mean for v in data]

    # For within-path predictions, subtract the held-out donor from each sum.
    totals = [fsum(column) for column in zip(*(center(p) for p in train))]
    n = len(train) - int(within)
    errors, baseline = [], []
    for p in test:
        for observed, total in zip(center(p), totals):
            predicted = (total - observed if within else total) / n
            errors.append((observed - predicted) ** 2)
            baseline.append(observed**2)
    variance = fsum(baseline)
    return 1 - fsum(errors) / variance if variance else None


def check_score(score, expected, locus):
    ok = (
        score is None
        if expected == ""
        else (score is not None and abs(score - float(expected)) < 1e-11)
    )
    require(ok, f"Score mismatch at {locus}: {score} vs {expected!r}")
