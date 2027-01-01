# Supplementary Table 11 · The same 178-bp insertion under two graph placements

## Purpose

Measure how an eight-base shift between Minigraph and Minigraph–Cactus changes which native measurements enter the MICB insertion on HG00438 haplotype 1.

## Input

[intervals.tsv](input/intervals.tsv) gives zero-based, half-open GRCh38 and donor bounds for the UCSD Minigraph overview and Minigraph–Cactus v2.1. [cpg.tsv](input/cpg.tsv) contains 17 native cytosines. [signals.tsv](input/signals.tsv) includes ONT accessibility intervals intersecting the union and the surrounding strand-specific Kinnex records. Both measurement files use one-based inclusive coordinates.

## Output

Two rows give inclusive intervals on CM089172.1, the preceding GRCh38 base, CpG counts, mean 5mC and accessibility percentages and RNA record counts. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Keep both bases of each CpG within the interval. Weight cytosines equally and accessibility values by the number of overlapping bases. Count either RNA strand. Each placement contains 15 CpGs, of which 13 are shared. The analysis starts from the two observed intervals and does not realign sequences.
