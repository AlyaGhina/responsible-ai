# Shared analysis specification

This spec covers the shared analysis code in `code/`. It is updated as the tasks progress.

## Miami plot (`code/miami.py`)

Added in task 2.2. Tests: `tests/test_miami.py` (`python -m pytest tests`).

### Purpose

Compare two sets of GWAS summary statistics on one figure: the first study's −log₁₀(p) points up and the second's points down, on a shared genomic x-axis.

### Input

- Tab-separated summary statistics, optionally gzipped.
- Required columns: `chromosome`, `base_pair_location`, `p_value`. Other columns are ignored.
- Chromosomes may be numbers, `chr`-prefixed names or `X`/`Y`/`MT`. `X` and `23` are treated as the same chromosome.
- Rows with a missing value or a p-value outside (0, 1] are dropped.
- **Both inputs must use the same genome build.** The code cannot check this, and mixing builds shifts the positions of one half relative to the other.

### Output

- **Layout:** two vertically stacked panels with a shared x-axis. The top panel shows the first input and the bottom panel shows the second, with its y-axis inverted.
- **Y-axis:** both panels use the same scale, from 0 to the largest −log₁₀(p) of either input plus 5%, so heights can be compared directly.
- **Significance line:** a red dashed line at p = 5 × 10⁻⁸ in both panels.
- **Genome-wide mode** (`chrom=None`):
  - chromosomes are placed end to end, in numeric order;
  - each chromosome's length is the largest position seen in either input, so both halves share the same x coordinates;
  - points alternate between two colours by chromosome, and labels sit at chromosome centres (23 is shown as X).
- **Single-chromosome mode** (`chrom=N`): the x-axis is the position in Mb. It is an error if neither input has variants on that chromosome.

### Interface

- **Python:** call `load_sumstats(path)` once per input, then `miami_plot(top, bottom, top_label, bottom_label, chrom=None, title=None)`, which returns a Matplotlib figure.
- **Command line:** `python code/miami.py --top A --bottom B --top-label .. --bottom-label .. [--chrom 19] --out file.png`.
- **Importing:** `code/` is not imported as a package, because its name clashes with Python's standard `code` module. Add `code/` to `sys.path` and `import miami`.

### Not in scope (yet)

- showing the p-value filters that were applied to the inputs.

Gene labels for lead variants were added in task 4; see the next section.

## Gene labels for lead variants (`code/genes.py`, `code/miami.py`)

Added in task 4. Tests: `tests/test_genes.py` and `tests/test_miami.py`.

### Purpose

Show which gene lies closest to each of the strongest peaks in a Miami plot, so readers can find the loci again. The label is the **nearest protein-coding gene**. It is a pointer to a locus. It does not claim that the gene is causal, and the figure says this.

### Inputs

- The two summary statistics tables, as for the Miami plot (`load_sumstats`). **Both must be on GRCh38**, the build of the annotation. In task 4, CAS is the lifted file from task 3 and IHD is used as provided.
- A GENCODE GTF, optionally gzipped, for example `OBiWoW-2026-responsible-ai/data/annotation/gencode.v50.primary_assembly.genes.gtf.gz`:
  - nine tab-separated columns: chromosome, source, feature, start, end, score, strand, frame, attributes; lines starting with `#` are comments;
  - coordinates are 1-based and inclusive, which is the same convention as `base_pair_location`, so no conversion is needed;
  - chromosome names have a `chr` prefix (`chr1`, `chrX`, `chrM`). They are converted with the same rules as the GWAS files, so `chrX` matches `X` and `23`;
  - records on other sequences (unplaced scaffolds such as `KI270...` and `GL000...`) are dropped;
  - only rows with feature `gene` and `gene_type "protein_coding"` are kept. `gene_name` is read from the attributes.

### Lead variant selection (per study, independently)

1. Sort the variants by p-value, lowest first. Ties are broken by chromosome and then position, so the result is reproducible.
2. Go down the list and accept a variant unless an already accepted variant is on the same chromosome less than 1 Mb (1,000,000 bp) away. Variants exactly 1 Mb apart are both allowed.
3. Stop when 6 variants have been accepted or the list ends. A study can therefore have fewer than 6 leads.

The number of leads (6) and the minimum distance (1 Mb) are parameters. An optional p-value threshold (`max_p`, off by default) excludes weaker variants. Selection uses the whole input, not only the chromosome shown in a single-chromosome plot.

### Nearest protein-coding gene

- Only genes on the same chromosome as the variant are considered.
- Distance from variant position `p` to gene `[start, end]`:
  - 0 if `start ≤ p ≤ end` (the gene overlaps the variant);
  - `start − p` if the variant lies before the gene;
  - `p − end` if it lies after the gene.
  Strand and transcription start site are ignored: the distance is to the gene body.
- The gene with the smallest distance is chosen. If several genes have the same distance (for example two overlapping genes), the one with the lowest start, and then the alphabetically first name, is chosen. The number of genes tied at that distance is reported in the lead table, so ties are not hidden.
- If the chromosome has no protein-coding gene in the annotation, the label is `no protein-coding gene`.

### Figure

- Each lead variant is circled in its half of the plot.
- Each lead gets a text label in a band of headroom at the outer edge of its panel: at the top of the upper panel and at the bottom of the lower, inverted panel. A thin line joins the label to the circled variant, so it is clear which peak a label refers to even after the label has been moved sideways.
- Labels in a panel are spread sideways so that they don't overlap. Each label stays as close as possible to its variant.
- Label text: the gene name in italics. If the gene doesn't overlap the variant, a second line gives the distance, for example `45 kb away`.
- When labels are shown, both panels get the same extra headroom, so the two halves still share one y-axis scale (this changes the 5% headroom rule above for labelled plots).
- A note under the plot says how the labels were chosen, names the annotation file, and states that the nearest gene is not necessarily the causal gene.
- Lead variants are labelled in genome-wide mode and in single-chromosome mode. In single-chromosome mode only the leads on that chromosome are shown.

### Lead table

The command line can write a TSV with one row per lead and study: study, rank, chromosome, position, p-value, nearest gene, gene ID, gene start, gene end, distance (bp) and the number of genes tied at that distance. This makes the labels checkable without reading them off the figure.

### Interface

- **Python:** `genes.load_protein_coding_genes(gtf)`, `genes.nearest_gene(genes, chrom, pos)`, `genes.annotate_leads(leads, genes)` and `miami.select_leads(df, n=6, min_distance=1_000_000, max_p=None)`. `miami_plot(..., top_leads=None, bottom_leads=None, note=None)` draws the labels when annotated lead tables are given.
- **Command line:** `python code/miami.py ... --genes GTF [--n-leads 6] [--min-distance 1000000] [--lead-max-p P] [--leads-out leads.tsv]`. Without `--genes` the plot is unchanged.

### Assumptions that need a decision

These are choices made where the task does not say what to do. Each is the current default and can be changed.

1. **No significance threshold.** The task asks for the six lowest p-values, so leads are selected even if they are not genome-wide significant (p ≥ 5 × 10⁻⁸). A label on a non-significant peak could be read as a finding. Alternative: only label variants with p < 5 × 10⁻⁸ (`--lead-max-p 5e-8`), which may give fewer than six.
2. **Distance to the gene body, not to the transcription start site.** Using the TSS would favour different genes for variants upstream of long genes.
3. **Ties between equally near genes** (mainly overlapping genes): one gene is shown, chosen by start position and then name. Alternatives: show all tied names, or prefer the gene whose TSS is closest. The tie count is in the lead table either way.
4. **"Nearest gene" is only a pointer.** The labelled gene is not necessarily the gene that explains the association. The figure note says this; check whether it is enough for the intended readers.
5. **Leads are chosen by p-value alone, per study.** A peak's most significant variant in CAS and in IHD may differ, so the same locus can get two different gene labels in the two halves. Labels are not matched between studies.
6. **The 1 Mb rule is a simple distance rule, not LD-based clumping.** Two independent signals less than 1 Mb apart are reported as one; one broad signal can still give two leads if it spans more than 1 Mb.
7. **Chromosome X.** Variants coded `23` or `X` are matched with `chrX` genes. Genes in the pseudoautosomal regions are taken from `chrX` only; `chrY` genes are never used for these GWAS.
8. **File name of the lifted CAS data.** The task 3 notebook writes `task3/CAS.GRCh38.tsv.gz`, while the task 4 description names `task3/CAS_GRCh38.tsv.gz`. The command uses the name given in the task 4 description; confirm which file exists.
9. **Which annotation version.** GENCODE v50 is used because it is the one provided. Gene names can change between releases.

## Liftover (`code/liftover.py`)

Added in task 3. Tests: `tests/test_liftover.py`. These need the `liftOver` program and the workshop chain file, and are skipped if either is missing.

### Purpose

Convert the positions in a summary statistics table from one genome build to another, so that two studies can be compared on the same coordinates.

### Behaviour

- **Input:** a DataFrame with `chromosome` and 1-based `base_pair_location`, plus a UCSC chain file (for example `data/liftover/hg19ToHg38.over.chain.gz`). Chromosome `23` is treated as `chrX`.
- **Conversion:** each position is converted as a 1-bp interval with UCSC `liftOver`.
- **Kept:** a row is kept only if it maps to a single base on the **same chromosome**. Rows that map to another chromosome, an alternative contig or a multi-base interval are returned as `unmapped`.
- **Minus-strand mappings:** `effect_allele` and `other_allele` are reverse-complemented, so they still describe the forward strand. Effect sizes are not changed, because the effect allele itself doesn't change.
- **Everything else:** all other columns and values are left unchanged.
- **Result:** `LiftoverResult(lifted, unmapped, n_flipped_strand)`, where `summary()` gives the counts.

### Interface

- **Python:** `liftover_sumstats(df, chain)`.
- **Command line:** `python code/liftover.py --input A.tsv.gz --chain chain.gz --out A.lifted.tsv.gz [--unmapped A.unmapped.tsv]`.

### Validation used in task 3

- **Known positions:** the APOE variants rs429358 and rs7412 move to their dbSNP GRCh38 positions.
- **Reference alleles:** on chromosome 21, one of the two alleles matches the reference base for 100% of SNVs, both before and after the liftover. This compares with 46% when GRCh37 positions are checked against hg38.
