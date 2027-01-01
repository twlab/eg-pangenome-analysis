# Epigenomic signals on human pangenome paths

Reproduce the figures and tables for the [WashU Epigenome Browser](https://github.com/twlab/eg3) pangenome study. Each folder has a README describing the question, inputs, script, expected results and limits. The default analyses run offline from the included measurements. No graph download, browser build or account is required.

**Start with [Figure 1](figures/figure-1/).** Moving a 178 bp insertion boundary at *MICB* leaves 15 CpGs in the interval but exchanges two of them. Mean methylation changes from 6.97% to 4.78%. [Table 11](tables/table-11/) traces the individual sites. [Table 12](tables/table-12/) extends the comparison to 88 loci.

**Two further checks** · [Figure 1d and Table 12](tables/table-12/) count 866 of 3,833 complete observations where an alternative boundary could change mean methylation by at least one percentage point while keeping the graph’s CpG count. Restricting placements to within eight bases reduces that count to 320. These are possible changes at selected loci. The [SVA audit](analyses/sva-links/) asks whether EG3 matches the correct sites across a 40-base shift.

[Interactive tutorial](https://github.com/twlab/eg-pangenome-demo) · [Path index builder](https://github.com/twlab/gbz-pathindex) · [Data sources and software revisions](SOURCES.md)

## Reproduce the results

Use Python 3.11 from the project root. For a quick check without installing packages, run `python run.py --verify` followed by `python run.py table-11 table-12 sva-links chr5-replay`. For all graphics, install the pinned dependencies below.

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py --list
python run.py figure-1 table-11
python run.py --all
```

Each script writes to its own ignored `output/` directory. Run without `-O` so numerical assertions stay active. The full run verifies input and reference checksums first, regenerates the figures and compares the table files byte for byte. Figure previews were rendered with Arial. Font substitution and differences in the rendering stack can change image bytes. Compare the numerical outputs and inspect the previews if the launcher flags a PNG difference.

## Figures

| Figure | Question | Reference |
| --- | --- | --- |
| [1](figures/figure-1/) | Which CpGs change under alternative alignments or insertion boundaries? | [PNG](figures/figure-1/preview.png) |
| [2](figures/figure-2/) | How does methylation differ at sites flanking polymorphic Alu insertions? | [PNG](figures/figure-2/preview.png) |
| [S1](figures/figure-s1/) | How sensitive are the estimates to sample selection? | [PNG](figures/figure-s1/preview.png) |
| [S2](figures/figure-s2/) | How accessible are the native paths? | [PNG](figures/figure-s2/preview.png) |
| [S3](figures/figure-s3/) | Where do Kinnex records overlap the MICB insertion? | [PNG](figures/figure-s3/preview.png) |
| [S4](figures/figure-s4/) | How long does it take to open three graph windows? | [PNG](figures/figure-s4/preview.png) |
| [S5](figures/figure-s5/) | How do two AluYb8 copies compare? | [PNG](figures/figure-s5/preview.png) |
| [S6](figures/figure-s6/) | Which CpGs correspond across two SVA lengths? | [PNG](figures/figure-s6/preview.png) |
| [S7](figures/figure-s7/) | What changes at the PTPRN2 insertion? | [PNG](figures/figure-s7/preview.png) |
| [S8](figures/figure-s8/) | How do paired differences vary across eight Alu loci? | [PNG](figures/figure-s8/preview.png) |
| [S9](figures/figure-s9/) | How sensitive is the chromosome 5 comparison to the site at −5? | [PNG](figures/figure-s9/preview.png) |
| [S10](figures/figure-s10/) | Which windows allow comparison of graph and pairwise CpG assignments? | [PNG](figures/figure-s10/preview.png) |

## Supplementary tables

| Table | Analysis | Display data |
| --- | --- | --- |
| [1](tables/table-01/) | Cross-length comparisons at matched loci | [TSV](tables/table-01/reference.tsv) |
| [2](tables/table-02/) | Verified HPRC release 2 accessions | [TSV](tables/table-02/reference.tsv) |
| [3](tables/table-03/) | Availability of matched CpG observations | [TSV](tables/table-03/reference.tsv) |
| [4](tables/table-04/) | Accessibility on intervals measured by both platforms | [TSV](tables/table-04/reference.tsv) |
| [5](tables/table-05/) | Kinnex records by insertion length at MICB | [TSV](tables/table-05/reference.tsv) |
| [6](tables/table-06/) | Live S3 requests at the MICB benchmark interval | [TSV](tables/table-06/reference.tsv) |
| [7](tables/table-07/) | Initial comparison of six insertion loci | [TSV](tables/table-07/reference.tsv) |
| [8](tables/table-08/) | Signed regional differences and absolute differences on common panels | [TSV](tables/table-08/reference.tsv) |
| [9](tables/table-09/) | Browser checks for the two donor matrices in Fig. 2 | [TSV](tables/table-09/reference.tsv) |
| [10](tables/table-10/) | Graph and signal tasks in the tested browser configurations | [TSV](tables/table-10/reference.tsv) |
| [11](tables/table-11/) | The same 178-bp insertion under two graph placements | [TSV](tables/table-11/reference.tsv) |
| [12](tables/table-12/) | Assay summaries across equivalent insertion boundaries | [TSV](tables/table-12/reference.tsv) |
| [13](tables/table-13/) | Error reduction before and after restricting the CpG set | [TSV](tables/table-13/reference.tsv) |

## Additional verification

[Chromosome 5 replay](analyses/chr5-replay/) compares the two saved browser lane orders with the calculations in Figure 2 and S9. It checks 766 paired observations and two CpG losses in 96 donors. A lane swap tests the sign convention. It does not add a donor.

[Chromosome 20 SVA](analyses/sva-links/) verifies the saved EG3 readouts against 99 profiles from [Figure S6](figures/figure-s6/). All 82 shared CpGs link, including 45 shifted by 40 bases. Three longer-only sites remain unpaired. The 799,596 software selections reuse two walks at one locus. An optional Node.js test invokes the pinned EG3 linker directly on the archived graph keys.

For focused tests of boundary membership, missing scores and partner assignment, run the following from this directory.

```sh
python tables/table-12/test_sensitivity.py
python analyses/sva-links/test_links.py
```

## Scope

The starting points include analysis-ready measurements, recorded benchmark observations, fixed alignments and browser captures. The scripts reproduce downstream calculations and plots. They do not reconstruct the underlying assemblies, realign raw DNA, query live services or repeat manual browser comparisons. See the [source notes](SOURCES.md) for coordinate conventions, study inputs and data-use terms. For reproducibility, record the Git commit when citing a result.
