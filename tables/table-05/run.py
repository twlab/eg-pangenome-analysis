"""Aggregate Kinnex overlaps once per MICB path, by insertion length."""
from collections import defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require


def main():
    groups = defaultdict(list)
    seen = set()
    for r in read(HERE / "input/overlaps.tsv"):
        require(r["path"] not in seen, "Duplicate path")
        seen.add(r["path"])
        groups[int(r["bp"])].append(r)
    rows = []
    for bp, paths in sorted(groups.items()):
        listed, plus, minus, near, combined = 0, 0, 0, 0, 0
        for r in paths:
            tracks = [
                r[k + "_overlap_bp"]
                for k in ("specific_plus", "specific_minus", "combined_minus")
            ]
            if not any(tracks):
                continue
            require(all(tracks), "Partially listed track set")
            listed += 1
            x, y, z = map(int, tracks)
            plus += x > 0
            minus += y > 0
            combined += z > 0
            if y > 0:
                near += -4 <= int(r["specific_minus_from_shared"]) <= 0
        rows.append([bp, len(paths), listed, plus, minus, near, combined])
    rows.append(["Total", *(sum(r[i] for r in rows) for i in range(1, 7))])
    publish(HERE, ["bp", "Paths", "Listed", "Plus", "Minus", "Near", "Combined"], rows)


if __name__ == "__main__":
    main()
