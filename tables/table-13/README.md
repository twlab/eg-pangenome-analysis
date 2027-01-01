# Supplementary Table 13 · Error reduction before and after restricting the CpG set

## Purpose

Test how the original prediction scores change when only CpGs that remain inside every allowed insertion boundary are retained.

## Input

[paths.tsv](../_shared/input/paths.tsv) gives path groups and shift limits. [matched.tsv](../_shared/input/matched.tsv) gives matched graph CpGs and original measurements. [scores.tsv](input/scores.tsv) records the archived site counts and fractional scores used to verify each fit.

## Output

Eight rows give eligible and retained loci, counts with lower error and median percentage reductions. Arrows show original and restricted scores over identical retained loci. Each Sites removed row is the subset that lost at least one key. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Hold the complete initial donors fixed. Require both bases inside every shifted interval on every contributing path. Repeat across the full shift range and within ±8 bp. Require five retained sites and six donors per group.

[profiles.py](../_shared/profiles.py) centers each profile again after site removal. Within-path predictions leave out each test donor. Across lengths, fit the primary group and test the other group. Recalculate the error reduction relative to donors’ own means and check each score to 1e−11 before summarizing.
