"""Summarize recorded live MICB browser sessions by reader and action."""
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require


def main():
    data = [
        r
        for r in read(HERE / "input/steps.tsv")
        if r["mode"] == "live" and r["locus"] == "MICB" and r["width"] == "3200"
    ]
    rows = []
    for build, reader in (("base", "Serial"), ("candidate", "Parallel")):
        for action in ("open", "zoom", "pan"):
            trials = [r for r in data if r["build"] == build and r["action"] == action]
            require(
                len(trials) == 6
                and {int(r["rep"]) for r in trials} == set(range(1, 7))
                and all(r["state"] == "ok" for r in trials),
                "Missing or invalid trial",
            )
            times = [float(r["ms"]) for r in trials]
            display = f"{median(times):,.0f} ({min(times):,.0f}–{max(times):,.0f})"
            summary = [
                f"{median(float(r[k]) for r in trials):,.0f}"
                for k in ("requests", "readActiveMs", "postQueryMs", "peakMiB")
            ]
            rows.append([reader, action.title(), display, *summary])
    publish(HERE, ["Reader", "Action", "Display (ms)", "GETs", "Active", "Final", "RSS"], rows)


if __name__ == "__main__":
    main()
