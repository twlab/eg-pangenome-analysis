# Supplementary Table 3 · Availability of matched CpG observations

## Purpose

Count complete profiles and identify which missing observations come from absent track records or unavailable tracks.

## Input

[targets.tsv](input/targets.tsv) counts requested paths by locus and panel. [paths.tsv](../_shared/input/paths.tsv) lists the paths and [matched.tsv](../_shared/input/matched.tsv) records each CpG’s status and percentage. Only the matched sites from the original profile tests enter these counts.

## Output

Two rows give complete over requested profiles, measured observations, measured zeros, missing records and observations on unavailable tracks. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Reconcile requested counts at each locus, then group by locus and path. A complete profile has a measured value at every matched site. Measured zeros count in both Measured and Zero. Missing and unavailable observations remain distinct and receive no imputed values.
