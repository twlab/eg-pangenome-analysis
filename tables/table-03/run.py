"""Count profile completeness and distinguish measured zeros from missing calls."""
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require
from _shared.profiles import profiles


def main():
    sample = profiles()
    requested = {
        (r["panel"], r["locus"]): int(r["requested"]) for r in read(HERE / "input/targets.tsv")
    }
    require(
        Counter((p.panel, p.locus) for p in sample) == requested,
        "Requested profiles differ by locus",
    )
    rows = []
    for panel in ("initial", "additional"):
        data = [p for p in sample if p.panel == panel]
        counts = Counter(status for p in data for status in p.statuses)
        complete = sum(len(p.values) == len(p.offsets) for p in data)
        zeros = sum(v == 0 for p in data for v in p.values.values())
        rows.append(
            [
                panel.title(),
                f"{complete:,} / {len(data):,}",
                f"{counts['measured']:,}",
                zeros,
                f"{counts['missing']:,}",
                counts["unavailable"],
            ]
        )
    publish(HERE, ["Set", "Complete", "Measured", "Zero", "Missing", "Unavailable"], rows)


if __name__ == "__main__":
    main()
