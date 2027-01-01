# Supplementary Table 2 · Verified HPRC release 2 accessions

## Purpose

Resolve the accession for each phase of HG01978, HG02257 and HG03516 by comparing complete sets of versioned contig names and lengths.

## Input

[haplotypes.tsv](input/haplotypes.tsv) contains the phase and length fields from the six HPRC v1.1.0 FASTA indexes, with the sample and phase prefixes split from each contig name. [genark.tsv](input/genark.tsv) and [ncbi.tsv](input/ncbi.tsv) contain independently recorded GenArk chromosome sizes and NCBI sequence report entries for the six candidate accessions. Each file describes 518 contigs.

## Output

One row per sample gives both matched accessions and their contig counts. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Check the two accession catalogs for exact agreement. Require each haplotype to match one complete accession and use each accession once. The phase labels follow the graph. The comparison makes no inference about parental origin.
