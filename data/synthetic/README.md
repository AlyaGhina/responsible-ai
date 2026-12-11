# Synthetic scoring data

This folder contains fictional genotypes for three participants and an Alzheimer's disease polygenic hazard score file for the optional scoring exercise. No real participant genotypes are included.

- `participants.bed`, `participants.bim` and `participants.fam`: PLINK genotype data on GRCh38.
- `SYNTH001.g.vcf`, `SYNTH002.g.vcf` and `SYNTH003.g.vcf`: corresponding sparse gVCFs covering selected sites only. An absent site is not necessarily homozygous reference.
- `PGS000026.txt.gz`: the [PGS Catalog scoring file PGS000026](https://www.pgscatalog.org/score/PGS000026/), from [Desikan et al. (2017)](https://doi.org/10.1371/journal.pmed.1002258). The file includes APOE haplotype entries as well as individual variants; its original genome build is not reported.
