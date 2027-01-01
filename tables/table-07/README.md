# Supplementary Table 7 · Initial comparison of six insertion loci

## Purpose

Track donor retention and estimate regional methylation differences in the initial six-locus survey.

## Input

[selection.tsv](input/selection.tsv) lists 270 selected donor–locus pairs with repeat annotations and verification flags. [proximal.tsv](input/proximal.tsv) records the paired percentages for the insertion-bearing (I) and direct (D) paths in the 300-bp flanks.

## Output

Each locus has selected, retained and eligible donor counts, a measured donor–CpG pair count and a signed mean in percentage points. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Keep pairs passing annotation and signal checks, including retained donors with no proximal measurements. Subtract D from I at measured sites. Average within donors with at least five pairs and then across donors with equal weights. An em dash withholds the mean below ten eligible donors.
