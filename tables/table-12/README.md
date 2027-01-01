# Supplementary Table 12 · Assay summaries across equivalent insertion boundaries

## Purpose

Can the same CpG count hide a change in mean methylation? We tested 3,980 donor–locus observations at 88 autosomal loci, using one haplotype per donor at each locus. The screen favored shared CpGs and excluded the separate *MICB* example. It measures sensitivity to possible placements on a fixed sequence. It does not estimate how often different graphs choose different boundaries.

The six comparisons below use the same 3,833 complete observations. Each cell counts observations where at least one qualifying pair differs by **one percentage point or more**. The rows are nested and overlap.

| Allowed pair | All equivalent starts | Within ±8 bp of the graph |
| --- | ---: | ---: |
| Any two placements | 1,136 (29.6%) | 638 (16.6%) |
| Two placements with equal CpG counts | 1,024 (26.7%) | 471 (12.3%) |
| Minigraph–Cactus and an alternative with its CpG count | 866 (22.6%) | 320 (8.3%) |

The middle row permits two alternatives, both away from the graph. Restricting each start to within 8 bp of the graph still allows these alternatives to be 16 bp apart. Only the last row requires one start at the graph boundary. An observation with no qualifying alternative stays in the denominator.

## Input

- [paths.tsv](../_shared/input/paths.tsv) supplies the fixed native intervals and inclusive shift bounds. The calculation uses the supplied bounds without reconstructing DNA or remapping reads.
- [cpg.tsv](input/cpg.tsv) contains the union of possible cytosines, with blanks for unmeasured sites. Recorded zeros are measurements.
- [queries.tsv](input/queries.tsv) identifies ONT, PacBio and strand-specific Kinnex queries. [segments.tsv](input/segments.tsv) gives the overlapping portions of the signal records within the union.

All offsets start at zero relative to the graph start. Ends are exclusive.

## Output

[reference.tsv](reference.tsv) contains the 12 reported outcomes including one- and five-point thresholds. Each run creates these files under `output/`.

| File | Contents |
| --- | --- |
| `table.tsv` | Recomputed display cells checked against the reference |
| `contrasts.tsv` | Six methylation comparisons with affected loci for each range |
| `ranges.tsv` | Pooled percentages and equally weighted means of per-locus percentages |
| `by-locus.tsv` | Counts for each of 88 loci in both ranges |
| `robustness.tsv` | Alternate eligibility rules for both thresholds |

In the output, `any`, `equal` and `anchored` denote the three rows above. A `swap` exchanges sites while preserving their count. The `anchored_swap` flag requires one placement at the graph. The `complete_` prefix restricts swap counts to observations with every measurement. [Figure 1d](../../figures/figure-1/) recomputes these comparisons directly from the same inputs.

## Script

Run [run.py](run.py) from this directory with Python 3.11. These scripts use only the standard library.

```sh
python run.py
python test_sensitivity.py
```

[sensitivity.py](sensitivity.py) enumerates all 177,670 placements. For shift *k* and length *L*, cytosine offset *x* qualifies if *k* ≤ *x* and *x* + 2 ≤ *k* + *L*. Both bases must fit. The mean weights each CpG equally. Thresholds use absolute differences between exact fractions of the recorded percentages. A change in the unthresholded mean must reach 10⁻⁹ percentage points.

Both ranges use observations with measurements across the entire union. Requiring at least five CpGs at every placement (`min5`) leaves 3,626 observations. Of these, 709 meet the graph-relative one-point rule across all shifts and 232 within 8 bp. Testing completeness only within 8 bp (`local_complete`) gives 321 of 3,836 instead of 320 of 3,833.

Accessibility uses overlap weights and requires full coverage at every placement. A change exceeds 10⁻¹⁰ percentage points. For RNA, the test asks whether either strand has a Kinnex record.

[verify.py](verify.py) runs automatically. It independently tracks entry and exit of each CpG, identifies distinct site sets by bit masks and checks every pair by integer cross multiplication. It checks the methylation display cells, all 176 locus-by-range rows, the pooled and equally weighted percentages and the three sensitivity rows. [test_sensitivity.py](test_sensitivity.py) covers zeros, threshold equality, shifts of eight versus nine bases, missing scores, two-base inclusion and repeated membership.
