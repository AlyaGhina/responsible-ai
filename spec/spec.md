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

- gene annotation;
- labelling lead variants;
- showing the p-value filters that were applied to the inputs.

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
