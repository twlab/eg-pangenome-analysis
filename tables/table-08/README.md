# Supplementary Table 8 · Signed regional differences and absolute differences on common panels

## Purpose

Compare signed Alu-bearing minus direct methylation differences with the magnitude of within-donor differences in direct/direct controls.

## Input

[selection.tsv](input/selection.tsv) identifies five new and three previously examined loci. [donors.tsv](input/donors.tsv) lists included donors by comparison group. [proximal.tsv](input/proximal.tsv) gives both percentages for graph CpGs in the 300-bp flanks. A blank score excludes that pair.

## Output

Eight rows give signed means, descriptive 95% intervals, counts of complete control-panel donors (A / D) and contrasts in percentage points. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11 and NumPy (tested with 1.24.3).

```sh
python run.py
```

For the signed mean, average first minus second within Alu/direct donors with at least five pairs. Withhold estimates below ten eligible donors. Resample eligible donors 10,000 times and report the 2.5th and 97.5th percentiles. The seeded NumPy draws use the first occurrence order of measured donors in the site table.

For the control comparison, keep sites measured in at least 80% of included donors in each group. Average absolute differences over that common panel within each complete donor. Subtract the direct/direct group mean from the Alu/direct group mean, requiring ten complete donors per group. These eligibility criteria differ from the signed analysis.
