# Supplementary Table 1 · Cross-length comparisons at matched loci

## Purpose

Test whether the methylation pattern learned at insertion length A predicts the same graph CpGs in samples carrying length B. Each row changes the samples used for fitting or testing.

## Input

[paths.tsv](../_shared/input/paths.tsv) identifies the initial and additional paths and the two length groups, primary (A) and other (B). [matched.tsv](../_shared/input/matched.tsv) contains their matched CpG measurements. [comparisons.tsv](input/comparisons.tsv) supplies the 44 eligible loci and archived fractional scores for verification.

## Output

Four rows report counts of loci with lower squared error, the median percentage reduction, inclusive quartiles and the initial median at exactly the same eligible loci. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Keep complete profiles and require six or more samples in each group. [profiles.py](../_shared/profiles.py) centers each sample on its own mean and averages the centered A profiles by site. The score is one minus the squared prediction error in B divided by the squared error around each B sample’s mean. A zero denominator leaves the score undefined. Check individual scores to 1e−11 before taking equally weighted summaries across loci. The pooled comparison reuses initial samples.
