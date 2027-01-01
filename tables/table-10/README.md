# Supplementary Table 10 · Graph and signal tasks in the tested browser configurations

## Purpose

Document how four tested workflows handled graph navigation, signal inspection, CpG pairing and reopening results at the two Alu loci and MICB.

## Input

[observations.tsv](input/observations.tsv) transcribes the 28 qualitative observations in the supplementary comparison. [probes.tsv](input/probes.tsv) records six reopened WashU selections. [jbrowse.tsv](input/jbrowse.tsv) and [graphoscope.tsv](input/graphoscope.tsv) document external calculations using local slice positions. [micb.tsv](input/micb.tsv) records the JBrowse interval counts.

The study tested WashU EG3 64.11.0 with navigation updates, JBrowse Web 5.0.0-rc.5 with GraphGenomeView 18.0.0, Graphoscope and UCSD PGB 2.12.0 in Chrome 159. Findings apply to those settings. “No control found” describes the tested menus and documentation.

## Output

Seven tasks appear as rows, with one column per browser. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Check the archived numerical evidence, including the six WashU selections, 49 pairs in each external analysis and MICB totals of 4,366 accessibility and 187 RNA intervals. Pivot the qualitative observations into the display matrix. The wording comes from manual observations. The numerical checks cannot establish interface capabilities or verify current software releases.
