# Supplementary Table 12 · Assay summaries across equivalent insertion boundaries

## Purpose

Assess how moving an insertion boundary affects CpG membership, mean methylation, accessibility and RNA overlap across 3,980 donor–locus observations at 88 autosomal loci.

## Input

[paths.tsv](../_shared/input/paths.tsv) supplies the fixed native intervals and inclusive shift bounds. [cpg.tsv](input/cpg.tsv) contains the union of possible cytosines with blanks for unmeasured sites. [queries.tsv](input/queries.tsv) identifies ONT, PacBio and strand-specific Kinnex queries. [segments.tsv](input/segments.tsv) gives the overlapping portions of the signal records within the union. Kinnex uses record presence alone. Offsets are zero-based relative to the graph start and interval ends are exclusive.

## Output

Eight outcomes give eligible observations, counts and percentages changed over all shifts and within ±8 bp, and affected loci over represented loci. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Enumerate all 177,670 previously established placements, keeping the insertion length fixed. Both CpG bases must fall inside. A swap requires different sets of the same size. For 5mC use only the 3,833 observations with complete measurements across the full union. Calculate the maximum minus minimum mean in percentage points. The numerical threshold for change is 1e−9 pp.

Weight accessibility by overlap and require full coverage at every placement. A change exceeds 1e−10 pp. For RNA, test whether either strand has a record. Keep the full-range denominator for the eight-base comparison. The original screen favored insertions with shared CpGs and excluded the separate MICB example.
