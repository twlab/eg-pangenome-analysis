# Supplementary Table 6 · Live S3 requests at the MICB benchmark interval

## Purpose

Compare serial and parallel graph readers while opening, zooming and panning a 3,200-bp window at GRCh38 chr6:31,502,001–31,505,200.

## Input

[steps.tsv](input/steps.tsv) records 36 live actions in six pairs of Chrome sessions. The original benchmark alternated which reader ran first. Each session reused its worker, halved the displayed width and then panned 1,600 bp right.

## Output

Six rows show median display time and its range, median GET count, active and final times in milliseconds, and median peak resident memory (RSS) in MiB. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Require six successful repetitions per reader and action. Active measures time with at least one graph or index request in progress. Final measures the time from the final query reply until the lanes display. RSS sums sampled Chrome processes. The script summarizes the saved sessions offline. The original timings depend on their network, machine and interval.
