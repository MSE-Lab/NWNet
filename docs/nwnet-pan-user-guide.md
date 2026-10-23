# NWNet `pan` Subcommand User Guide

This document describes the `nwnet pan` subcommand in detail: its functionality, input formats, parameters, core algorithms (Core/SoftCore/Shell/Cloud classification, rarefaction curve and Heaps' law fitting, etc.), output contents, and usage examples, to help users perform pangenome (Pan-genome) structure analysis on a set of orthogroup results.

## 1. Overview

`nwnet pan` performs pangenome structure analysis on the **results of a single clustering run (Orthogroups)**. Typical use cases include:

```text
1. Assess the core-genome (Core genome) and pan-genome (Pan genome) sizes of a set of genomes (strains/species);
2. Determine whether the pangenome of the species/taxon is "open" (Open) or "closed" (Closed);
3. Identify each genome's private (Private) genes/orthogroups to support phenotype-genotype association analysis;
4. Generate the Core/SoftCore/Shell/Cloud classification table, orthogroup size distribution, gene presence/absence heatmap, and other visualizations for reports or paper figures.
```

The command is registered in `nwnet/parameters.py` (parameter definition `add_pan_arguments`) and `nwnet/cli.py` (execution logic); the core algorithms and report generation live in the `nwnet/pan/` package:

```text
nwnet/pan/loader.py    input file parsing, gene-to-genome mapping/inference
nwnet/pan/stats.py     Core/SoftCore/Shell/Cloud classification, single-copy core, genome-level statistics, size distribution
nwnet/pan/curve.py     rarefaction curve computation + Heaps' law fitting
nwnet/pan/plot.py      rarefaction curve plot, category pie/bar chart, size distribution plot, presence/absence heatmap, private-gene bar chart, PCA/MDS scatter plot
nwnet/pan/ordination.py PCA (principal component analysis) and classical MDS/PCoA — dimensionality reduction and clustering of genomes based on the gene presence/absence matrix
nwnet/pan/report.py    terminal summary / Markdown report / JSON / CSV / TSV export
```

## 2. Command-line Usage

```bash
nwnet pan \
    -i path/to/orthofinder_result \
    -o ./pan_report
```

### Parameters

| Parameter | Short | Required | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `--input` | `-i` | Yes | - | Path to the orthogroup results (a file or directory; see the format description below) |
| `--output-dir` | `-o` | Yes | - | Output directory for the analysis report (`report.md`, `summary.json`, csv/tsv files, and `plots/`) |
| `--format` | - | No | `auto` | Input file format; one of `auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv` |
| `--genome-map` | - | No | `None` | Explicitly provide a two-column `gene_id -> genome` TSV that overrides the automatically inferred gene-to-genome mapping |
| `--genome-delimiter` | - | No | `_` | When `--genome-map` is not provided, the delimiter used to infer genome names from gene-ID prefixes (has no effect for the `orthofinder_tsv` format, which uses column names directly as genome names) |
| `--core-threshold` | - | No | `0.99` | Minimum genome presence ratio required for the Core classification |
| `--softcore-threshold` | - | No | `0.95` | Minimum genome presence ratio required for the SoftCore classification |
| `--shell-threshold` | - | No | `0.15` | Minimum genome presence ratio required for the Shell classification (below this value it is classified as Cloud) |
| `--curve-permutations` | - | No | `100` | Number of random permutations of the genome addition order when computing the rarefaction curve |
| `--seed` | - | No | `42` | Random seed used for rarefaction-curve sampling and heatmap subsampling |
| `--fit-heaps` / `--no-fit-heaps` | - | No | `True` | Whether to fit Heaps' law to the rarefaction curve to determine whether the pangenome is open or closed |
| `--fit-core-decay` / `--no-fit-core-decay` | - | No | `True` | Whether to fit an exponential decay (saturation) model to the Core-genome decay curve to estimate the asymptotic size of the core genome |
| `--bootstrap-saturation` / `--no-bootstrap-saturation` | - | No | `True` | Whether to bootstrap-resample the rarefaction-curve permutation samples to estimate confidence intervals for the Heaps fit parameters, the extrapolated pangenome size, and the asymptotic core genome size |
| `--bootstrap-n` | - | No | `200` | Number of bootstrap resamples (set to `0` to disable this estimation) |
| `--extrapolation-factor` | - | No | `2.0` | Multiplier relative to the current number of genomes when extrapolating the pangenome size (e.g. `2.0` predicts the size at 2x the number of genomes) |
| `--pca` / `--no-pca` | - | No | `True` | Whether to run PCA on the gene presence/absence matrix, with genomes as samples and orthogroups as features, to observe genome clustering/grouping at the gene-content level |
| `--mds` / `--no-mds` | - | No | `True` | Whether to run classical MDS/PCoA clustering analysis on inter-genome distances |
| `--ordination-components` | - | No | `2` | Number of principal components/coordinate axes to retain for PCA/MDS |
| `--mds-metric` | - | No | `jaccard` | Inter-genome distance metric used by MDS/PCoA; one of `jaccard`/`hamming` |
| `--heatmap-sample-frac` | - | No | `0.2` | Random sampling fraction of Shell/Cloud orthogroups in the presence/absence heatmap |
| `--heatmap-core-cap` | - | No | `None` (unlimited) | Maximum number of Core/SoftCore orthogroups shown in the heatmap (randomly sampled if exceeded) |
| `--plots` | - | No | `all` | Which plots to generate: `all`, `none`, or a comma-separated subset of `curve,pie,freq,heatmap,private,pca,mds` |
| `--plot-format` | - | No | `png` | Plot output format; one of `png`/`pdf`/`svg` |
| `--force` | `-f` | No | `False` | Whether to force-overwrite the output directory if it already exists and is non-empty |

> Validation rule: `1.0 >= --core-threshold >= --softcore-threshold >= --shell-threshold >= 0.0` must hold; otherwise the command errors out.

## 3. Supported Input Formats

`-i` can point to either a file or a directory. The program automatically detects standard files via `resolve_cluster_file` in `nwnet/compare/loader.py` using the following priority order (shared with the `compare` subcommand):

```text
<dir>/Orthogroups/Orthogroups.txt
<dir>/Orthogroups/Orthogroups.tsv
<dir>/Orthogroups.txt
<dir>/Orthogroups.tsv
<dir>/clusters.tsv
<dir>/clusters.txt
```

Three concrete formats are supported (auto-detected via `detect_file_format` when `--format auto` is used):

1. **NWNet / MCL list format** (`txt` / `nwnet_txt`): each line is `clusterID: gene1 gene2 ...`;
2. **OrthoFinder matrix format** (`orthofinder_tsv`): a TSV with a header, where the first column is the cluster ID and each remaining column corresponds to a genome, with genes within each cell separated by commas;
3. **Generic two-column mapping format** (`two_column_tsv`): `gene_id <TAB> cluster_id` (or the reverse, auto-detected).

The concrete examples for the three formats are exactly the same as for the `compare` subcommand; see section 3 of `nwnet-compare-user-guide.zh.md`.

## 4. Gene-to-Genome Mapping

`pan` analysis needs to know which genome each gene belongs to in order to compute the presence/absence matrix. `nwnet/pan/loader.py` determines the mapping in the following priority order (`load_pan_input`):

1. **Explicit mapping (`--genome-map`)**: provide a two-column `gene_id <TAB> genome` TSV. If the mapping does not cover all genes in the cluster file, an error is raised with examples of the missing genes;
2. **Automatic inference from the OrthoFinder matrix format**: when the input itself is in `orthofinder_tsv`/`matrix_tsv` format, the genome for each gene is parsed directly from the header column names (`infer_genome_from_orthofinder_tsv`), with no extra parameters required;
3. **Gene-ID prefix inference (default, `--genome-delimiter`)**: the prefix of the gene ID before the delimiter (default `_`) is taken as the genome name (`infer_genome_from_gene_ids`). For robustness, the program automatically picks, between the user-specified delimiter and common candidates (`|`, `_`), the delimiter that **yields a reasonable number of prefix groups between 1 and the total number of genes** (`_pick_best_delimiter`).
   - If the inference yields only 1 genome, or if the number of genomes equals the total number of genes (indicating a wrong delimiter choice), it errors out and suggests using `--genome-map` or adjusting `--genome-delimiter`.

## 5. Core Algorithms in Detail

### 1. Orthogroup Classification (Core / SoftCore / Shell / Cloud)

The core logic lives in `nwnet/pan/stats.py`:

- First build the **presence matrix** `presence_matrix[cluster_id][genome] = number of genes from that genome in that cluster` (`build_presence_matrix`);
- For each cluster compute the **presence ratio** `ratio = number of genomes in which the cluster appears / total number of genomes`, and classify it by threshold (`classify_clusters`):

| Category | Condition (default thresholds) |
| :--- | :--- |
| Core | `ratio >= core_threshold` (default `0.99`) |
| SoftCore | `softcore_threshold <= ratio < core_threshold` (default `0.95`) |
| Shell | `shell_threshold <= ratio < softcore_threshold` (default `0.15`) |
| Cloud | `ratio < shell_threshold` |

- **Single-copy Core**: among the Core clusters, further select those in which every genome has **exactly 1 copy** (`find_single_copy_core`); commonly used for building species trees / core-genome evolutionary analyses;
- **Orthogroup size distribution**: counts clusters binned by the number of genes in the cluster (`1 (singleton)`, `2-5`, `6-20`, `21-100`, `>100`), and separately counts the number of singletons (size 1) (`compute_size_distribution`).

### 2. Genome-level Statistics

`compute_genome_stats` computes, for each genome:

```text
total_genes         total number of genes in this genome
orthogroup_count    total number of orthogroups this genome participates in
private_genes       number of genes in clusters that appear only in this genome (a cluster containing only 1 genome)
private_orthogroups number of clusters (Private OGs) that appear only in this genome
```

### 3. Rarefaction Curve and Heaps' Law Fitting

The core logic lives in `nwnet/pan/curve.py` (`compute_rarefaction_curve` / `fit_heaps_law`):

- Randomly shuffle the genome order `--curve-permutations` times (default 100), and each time "add" genomes one by one in the shuffled order, accumulating statistics:
  - **Pan-genome curve**: the cumulative number of orthogroups that have appeared so far (union; monotonically non-decreasing with the number of genomes);
  - **Core-genome curve**: the number of orthogroups shared by all genomes added so far (intersection; monotonically non-increasing with the number of genomes);
- For each number of genomes `N` (1..total), take the mean and standard deviation across all replicates to obtain `pan_mean/pan_std/core_mean/core_std`; the full trajectory of each permutation is also retained (`pan_trajectories`/`core_trajectories`) for later bootstrap confidence-interval estimation;
- **Heaps' law fitting**: fit the `pan_mean` curve by least-squares linear regression in log-log space, with the model `pan_size(N) = kappa * N^gamma`:
  - `gamma > ~0.05`: the pangenome is classified as **open (Open)**, i.e. new gene families continue to be discovered as more genomes are added;
  - `gamma` close to `0`: classified as **closed (Closed)**, i.e. additional genomes essentially no longer contribute new orthogroups;
  - The `R²` goodness of fit is also reported.

### 4. Core-genome Decay Curve Fitting (saturation model, `--fit-core-decay`)

In addition to Heaps' law, `fit_core_genome_decay` in `nwnet/pan/curve.py` fits an **exponential decay (saturation) model** to the `core_mean` curve:

```text
core_size(N) = core_inf + amplitude * exp(-alpha * (N - 1))
```

- `core_inf`: the estimated **asymptotic (saturated) size** of the core genome, i.e. the size the core genome is expected to shrink to as the number of genomes tends to infinity;
- `amplitude`: the difference between the initial core-genome size and the asymptotic size;
- `alpha`: the decay rate; larger values mean the core genome shrinks faster as genomes are added;
- Fitting approach: for a fixed `alpha`, the model reduces to a linear regression on `core_inf` and `amplitude` (`x = exp(-alpha*(N-1))`), so the program performs a coarse logarithmic grid search over `alpha` plus a local ternary-search refinement, selecting the solution with the smallest residual sum of squares, relying only on the standard library throughout (no SciPy dependency is introduced).

### 5. Saturation and Confidence-Interval Estimation (Bootstrap, `--bootstrap-saturation`)

To assess the robustness of the Heaps fit and the Core decay fit, `bootstrap_saturation_estimate` in `nwnet/pan/curve.py` performs **resampling with replacement** on the `--curve-permutations` permutation trajectories of the rarefaction curve (`--bootstrap-n` times, default 200):

- Each resample: draw, with replacement, as many permutations as the original sample size from all permutation trajectories, and take their mean to obtain one bootstrap-replicated Pan/Core curve;
- For each replicated curve, re-fit Heaps' law and the Core decay model separately, and collect the distributions of `gamma`, `kappa`, the extrapolated pangenome size (at `--extrapolation-factor` (default 2.0) times the current number of genomes), and the asymptotic core-genome size `core_inf`;
- Take the 2.5%/97.5% quantiles of the distribution as the 95% confidence interval, yielding:
  - confidence intervals for Heaps `gamma`/`kappa` (reflecting how robust the pangenome-openness assessment is);
  - a point estimate and confidence interval for the pangenome size at the extrapolated number of genomes;
  - a point estimate and confidence interval for the asymptotic core-genome size.

> Setting `--bootstrap-n 0` or `--no-bootstrap-saturation` disables this estimation to save computation time (the runtime increases noticeably for large datasets with a large `--bootstrap-n`).

### 6. Genome Clustering: PCA and MDS/PCoA (`--pca` / `--mds`)

In addition to the curve-based analyses, `nwnet/pan/ordination.py` also provides genome clustering analysis based on the **gene presence/absence matrix** (rather than sequence similarity), to observe similarities and groupings among genomes from the "gene content" perspective:

- **Data construction**: `build_genome_presence_vectors` converts `presence_matrix` into an `n_genomes x n_clusters` 0/1 matrix, where each row is a genome's presence/absence vector over all orthogroups;
- **PCA (`compute_pca`)**: after column-mean centering the matrix, SVD decomposition is used (numerically equivalent to eigendecomposition of the covariance matrix, but avoids explicitly constructing a large feature-by-feature matrix) to obtain principal-component coordinates and the explained-variance ratio of each component, keeping the top `--ordination-components` (default 2) components;
- **MDS/PCoA (`compute_mds`)**: first compute the pairwise distance matrix between genomes (`--mds-metric`, default `jaccard`: `1 - intersection/union`; alternatively `hamming`: the fraction of orthogroups whose presence/absence differs), then double-center the squared distance matrix (Gower transformation) and perform eigendecomposition to obtain classical MDS coordinates and the explained proportion of each axis;
- Both rely only on `numpy` (already an existing project dependency), introducing no additional third-party libraries;
- The results are written to both the terminal summary and `report.md` (including a coordinate table of each genome on the first few principal components/axes), as well as to `summary.json` (the `pca`/`mds` fields), and scatter plots `plots/pca_scatter.<fmt>` and `plots/mds_scatter.<fmt>` are generated (each point labeled with the genome name, with axis titles showing the corresponding explained-variance ratio);
- If there are fewer than 2 genomes or no orthogroups at all, `None` is returned and that part is skipped in the report; `--no-pca`/`--no-mds` can disable each independently.

> PCA/MDS focus on the similarity in the presence/absence pattern of "which genes are present", and are complementary to — not a replacement for — phylogenetic trees built from sequence alignments; if a more rigorous phylogenetic analysis is needed (e.g. tree building based on core-gene SNPs or concatenated multi-gene alignments), use a dedicated phylogenetic subprogram (to be provided separately later).

## 6. Output Contents

### 1. Terminal Summary (always printed)

```text
==================== Pan-genome Analysis Summary ====================
Dataset (Orthogroups): 149,437 genes across 8,545 orthogroups, 12 genomes

[Orthogroup Category Distribution]
  Core (>= 99%):       3,214 (37.6%)
  SoftCore (>= 95%):   612 (7.2%)
  Shell (>= 15%):      2,548 (29.8%)
  Cloud (< 15%):       2,171 (25.4%)
  Single-copy Core OGs:          2,987
  Singleton OGs (size = 1):      1,340

[Orthogroup Size Distribution]
  1 (singleton)    1,340
  2-5              3,102
  6-20             2,455
  21-100           1,398
  >100             250

[Pan-genome Openness (Heaps' Law fit)]
  kappa = 3521.480, gamma = 0.2137, R^2 = 0.9856
  Pan-genome appears to be: OPEN

[Core-genome Depletion Curve Fit]
  core_size(N) = 2890.3 + 1204.1 * exp(-0.1823 * (N-1)), R^2 = 0.9912
  Estimated asymptotic (saturated) core genome size: ~2890 orthogroups

[Saturation Estimate (bootstrap, n=200)]
  gamma 95% CI: [0.1980, 0.2295] (mean 0.2138)
  Predicted pan-genome size at N=24 (x2 genomes): 9875 (95% CI: [9312, 10420])
  Asymptotic core genome size: 2888 (95% CI: [2801, 2967])

[PCA of Gene Presence/Absence Matrix]
  Components: 2
  Explained variance ratio: 42.3%, 18.7%

[MDS of Gene Presence/Absence Matrix]
  Components: 2, distance=jaccard
  Explained variance ratio: 55.1%, 15.2%

[Top Genomes by Private Gene Count]
  GenomeA              private_genes=482  private_OGs=210
  ...
=======================================================================
```

### 2. Detailed Report Files (written to `-o/--output-dir`)

| File | Contents |
| :--- | :--- |
| `report.md` | Complete Markdown report: overview, category distribution table, size distribution table, Heaps' law fit results, genome-level statistics table, figure descriptions |
| `summary.json` | Structured summary (dataset information, thresholds, category counts, single-copy core count, singleton count, size distribution, per-genome statistics, Heaps fit parameters `heaps_fit`, Core decay fit parameters `core_genome_fit`, saturation confidence intervals `saturation_estimate`, PCA results `pca`, MDS results `mds`), convenient for automated script parsing |
| `gene_presence_absence.csv` | Complete presence/absence matrix: `Orthogroup, Category, <gene count per genome...>` |
| `private_genes_per_genome.tsv` | `total_genes/orthogroup_count/private_genes/private_orthogroups` for each genome, sorted by `private_genes` in descending order |
| `plots/rarefaction_curve.<fmt>` | Rarefaction curve plot: Pan-genome and Core-genome curves (with standard-deviation shaded regions), the Heaps' law fitted dashed line, and the Core-genome exponential decay fitted dashed line (with a horizontal reference line at the asymptotic value) |
| `plots/pan_categories.<fmt>` | Core/SoftCore/Shell/Cloud classification pie chart + bar chart |
| `plots/og_size_distribution.<fmt>` | Orthogroup size distribution bar chart |
| `plots/presence_heatmap.<fmt>` | Gene presence/absence heatmap, sorted by `Core -> SoftCore -> Shell -> Cloud`, with Shell/Cloud sampled by `--heatmap-sample-frac` and Core/SoftCore capped by `--heatmap-core-cap`, to avoid overly large figures for large datasets |
| `plots/private_genes_per_genome.<fmt>` | Horizontal bar chart of private gene counts per genome |
| `plots/pca_scatter.<fmt>` | PCA scatter plot based on the gene presence/absence matrix, one point per genome with its name labeled, with axes showing the explained-variance ratio of the corresponding principal components |
| `plots/mds_scatter.<fmt>` | MDS/PCoA scatter plot based on inter-genome distances (`--mds-metric`), one point per genome with its name labeled |

The `--plots` parameter can be used to generate only a subset of plots (e.g. `--plots curve,pie`) or to skip them entirely (`--plots none`); when skipped, `report.md`, `summary.json`, and the csv/tsv files are still written. If the output directory already exists and is non-empty, it errors out by default and prompts you to use `-f/--force` to overwrite.

## 7. Usage Examples

### Example 1: pangenome analysis from OrthoFinder results using all default parameters

```bash
nwnet pan \
    -i orthofinder_wd/Results_Aug28 \
    -o ./pan_report
```

### Example 2: explicitly provide a genome mapping file and overwrite the existing old report

```bash
nwnet pan \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --genome-map genome_map.tsv \
    -o ./pan_report \
    -f
```

### Example 3: adjust classification thresholds, generate only the rarefaction curve and category pie chart, and increase permutations for a smoother curve

```bash
nwnet pan \
    -i test_ecoli_GBR_bitscore \
    --core-threshold 0.95 \
    --softcore-threshold 0.90 \
    --shell-threshold 0.10 \
    --curve-permutations 500 \
    --plots curve,pie \
    -o ./pan_report_custom
```

### Example 4: limit the heatmap size when there are many genomes to avoid overly large figures

```bash
nwnet pan \
    -i orthofinder_wd/Results_Aug28 \
    --heatmap-sample-frac 0.05 \
    --heatmap-core-cap 500 \
    -o ./pan_report_large
```

## 8. Key Points for Interpreting Results (practical tips)

```text
1. The closer Heaps' law gamma is to 1, the more new orthogroups each additional genome
   still contributes (a highly open pangenome, common in species with high niche/genome
   diversity); gamma close to 0 indicates that the genome set is already near saturation
   (closed);
2. The Core + SoftCore proportion can serve as a rough measure of the "core conservation"
   of the genome set; a higher proportion indicates closer relatedness among the analyzed
   strains/species and more conserved genome structure;
3. Genomes ranked high by private gene count usually correspond to significant horizontal
   gene transfer, niche specialization, or anomalies in genome assembly/annotation quality
   (e.g. contamination, or fragmentation producing many single-gene clusters); it is
   recommended to cross-check with genome quality metrics (e.g. BUSCO, N50);
4. If a genome's Private OG count is far higher than similar genomes, it may also be a
   false positive caused by misconfigured gene-to-genome mapping
   (`--genome-delimiter`/`--genome-map`), which should be checked first.
```

## 9. Related Code Locations

```text
nwnet/parameters.py   add_pan_arguments / pan_parameters_from_args / PanParameters
nwnet/cli.py          entry point for the pan subcommand execution
nwnet/pan/loader.py   file parsing, gene-to-genome mapping/inference (PanGenomeData / load_pan_input)
nwnet/pan/stats.py    Core/SoftCore/Shell/Cloud classification, genome statistics, size distribution (compute_pan_stats)
nwnet/pan/curve.py    rarefaction curve computation, Heaps' law fitting, Core decay saturation fitting, and bootstrap confidence-interval estimation
                      (compute_rarefaction_curve / fit_heaps_law / fit_core_genome_decay / bootstrap_saturation_estimate)
nwnet/pan/plot.py     plotting of the various figures
nwnet/pan/report.py   terminal summary, Markdown report, JSON/CSV/TSV export (PanResult / run_pan_analysis / write_pan_reports)
tests/test_pan.py     corresponding unit tests
```
