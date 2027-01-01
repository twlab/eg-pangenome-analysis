"""Shared TSV utilities for the supplementary tables."""

import csv
from pathlib import Path

INPUT = Path(__file__).resolve().parent / "input"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    """Stream field mappings, preserving empty cells and literal zeros."""
    with path.open(encoding="utf-8", newline="") as source:
        yield from csv.DictReader(source, delimiter="\t")


def publish(folder, header, rows):
    """Write computed results first, then compare every display cell."""
    out = folder / "output" / "table.tsv"
    out.parent.mkdir(exist_ok=True)
    with out.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    expected = (folder / "reference.tsv").read_text(encoding="utf-8").splitlines()
    actual = out.read_text(encoding="utf-8").splitlines()
    require(len(actual) == len(expected), f"{folder.name} row count differs")
    for n, (generated, reference) in enumerate(zip(actual, expected), 1):
        require(
            generated == reference, f"{folder.name} row {n} differs\n{generated}\n{reference}"
        )
    print(f"{folder.name} matched reference.tsv ({len(actual)-1} data rows)")


def junction(locus):
    chrom, position = locus.split(":")
    return f"{chrom}:{int(position):,}"


def signed(value):
    return f"{value:+.2f}".replace("-", "−")
