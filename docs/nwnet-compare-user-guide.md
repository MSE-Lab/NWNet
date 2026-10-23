# NWNet `compare` Subcommand User Guide

This document describes in detail the functionality, input formats, parameters, evaluation metric algorithms, output contents, and usage examples of the `nwnet compare` subcommand, helping users quantitatively compare inference results for different orthogroups.

## 1. Overview

`nwnet compare` compares the agreement and differences between **two sets of clustering (orthogroup) results**. Typical use cases include:

```text
1. Agreement assessment between NWNet results and OrthoFinder (or another tool) results;
2. Comparison of NWNet results on the same dataset under different parameters (such as inflation, GBR_MAD threshold);
3. Partition agreement assessment for any two clustering/grouping results (not limited to orthogroups).
```

The command is registered in `nwnet/parameters.py` (parameter definitions in `add_compare_arguments`) and `nwnet/cli.py` (execution logic); the core algorithms and report generation live in the `nwnet/compare/` package:

```text
nwnet/compare/loader.py    Input file parsing and automatic format detection
nwnet/compare/metrics.py   Clustering similarity metrics + Jaccard matching + Split/Merge detection
nwnet/compare/report.py    Terminal summary / Markdown report / JSON / TSV export
```

## 2. Command-line Usage

```bash
nwnet compare \
    -a path/to/nwnet_result \
    -b path/to/orthofinder_result \
    --name-a NWNet \
    --name-b OrthoFinder \
    -o ./comparison_report
```

### Parameters

| Parameter | Short | Required | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `--input-a` | `-a` | Yes | - | Path to dataset A (file or directory; see format notes below) |
| `--input-b` | `-b` | Yes | - | Path to dataset B |
| `--output-dir` | `-o` | No | `None` | Output directory for the detailed report; if omitted, only a summary is printed to the terminal |
| `--name-a` | - | No | `Dataset_A` | Display name for dataset A (used in the terminal and report) |
| `--name-b` | - | No | `Dataset_B` | Display name for dataset B |
| `--format-a` | - | No | `auto` | File format of dataset A; choices: `auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv` |
| `--format-b` | - | No | `auto` | File format of dataset B; same as above |
| `--unassigned-mode` | - | No | `ignore` | How to handle genes that appear on only one side; see below |
| `--min-split-genes` | - | No | `2` | Minimum gene-count threshold for the member components when determining Split/Merge events |
| `--min-split-ratio` | - | No | `0.1` | Minimum fraction threshold for the member components when determining Split/Merge events |
| `--force` | `-f` | No | `False` | Whether to forcibly overwrite if the output directory already exists and is non-empty |

## 3. Supported Input Formats

`-a`/`-b` can be a file or a directory. For a directory, the program automatically probes for standard files in the following priority order (`resolve_cluster_file`):

```text
<dir>/Orthogroups/Orthogroups.txt
<dir>/Orthogroups/Orthogroups.tsv
<dir>/Orthogroups.txt
<dir>/Orthogroups.tsv
<dir>/clusters.tsv
<dir>/clusters.txt
```

> **Note**: If you pass OrthoFinder's top-level working directory (e.g. `orthofinder_wd`), its actual results are usually nested under `Results_<date>/Orthogroups/Orthogroups.tsv`. `resolve_cluster_file` does not automatically recurse down into the `Results_<date>` level; you must explicitly point to the `Results_<date>` directory or a deeper path, for example:
> ```bash
> nwnet compare -a test_ecoli_GBR_bitscore -b orthofinder_wd/Results_Aug28 ...
> ```

When `--format-a`/`--format-b` is `auto` (the default), `detect_file_format` reads the first two lines of the file to determine the specific format automatically; you can also specify it explicitly via the parameters to skip auto-detection. The following three specific formats are supported:

### 1. NWNet / MCL list format (`txt` / `nwnet_txt`)

One cluster per line, formatted as `clusterID: gene1 gene2 gene3 ...` (genes separated by spaces):

```text
OG0000000: geneA geneB geneC
OG0000001: geneD geneE
```

### 2. OrthoFinder matrix format (`orthofinder_tsv`)

A TSV with a header row. The first column is the cluster ID, each remaining column corresponds to one genome, and genes within a cell are comma-separated:

```text
Orthogroup	Genome1	Genome2
OG0000000	geneA, geneB	geneC
OG0000001	geneD	geneE
```

### 3. Generic two-column mapping format (`two_column_tsv`)

The most generic `gene_id <TAB> cluster_id` two-column format (or the reverse, `cluster_id <TAB> gene_id`; the program automatically determines which column is genes and which is clusters by counting the unique values in each column: the column with more unique values is treated as the gene column):

```text
geneA	OG0000000
geneB	OG0000000
geneC	OG0000001
```

If the first line contains keywords such as `gene`/`protein`/`seq`/`id`/`cluster`/`og`/`group`, it is recognized as a header row and skipped.

## 4. Gene Set Alignment (`--unassigned-mode`)

The full gene sets covered by the two datasets may not be identical (for example, one side may have filtered out short sequences or left some genes unassigned). `--unassigned-mode` controls how to handle genes that appear on only one side:

| Value | Behavior |
| :--- | :--- |
| `ignore` (default) | Compute partition agreement metrics (ARI/AMI/NMI/...) only on the **gene intersection** of the two datasets; genes that appear on only one side do not participate in this part of the statistics |
| `singleton` | Take the **gene union** of the two datasets; a gene that appears only in A is treated as an independent single-element cluster on the B side (and vice versa), so that the penalty of "not covered by the other side" is reflected in the metric computation |

Regardless of which mode is chosen, the Jaccard overlap distribution and Split/Merge event detection are always based on the original cluster memberships of each dataset (unaffected by this parameter).

## 5. Evaluation Metric Algorithms in Detail

The core metric computations live in `nwnet/compare/metrics.py`, implemented entirely in pure Python (no scikit-learn dependency), and have been numerically validated against the corresponding `scikit-learn` functions (error < 1e-6 across multiple random datasets).

### 1. Partition Agreement Metrics

Dataset A's cluster labels are treated as the reference classes, and dataset B's cluster labels are treated as the predicted clusters to be evaluated:

| Metric | Meaning | Range |
| :--- | :--- | :--- |
| **ARI** (Adjusted Rand Index) | Pairwise gene agreement, corrected for the expected value of random clustering | Approx. [-1, 1]; 1 means complete agreement |
| **AMI** (Adjusted Mutual Information) | Information-entropy-based mutual information, likewise corrected for random expectation; more robust to unbalanced cluster counts and cluster-size distributions | Approx. [-1, 1]; near 0 means no better than random partitioning |
| **NMI** (Normalized Mutual Information) | Mutual information normalized by the (geometric) mean of the entropies of the two partitions | [0, 1] |
| **FMI** (Fowlkes-Mallows Index) | Geometric mean of pairwise Precision and Recall | [0, 1] |
| **Homogeneity** | Whether each cluster in dataset B contains members from only a single class in dataset A (with A as the reference) | [0, 1] |
| **Completeness** | Whether all members of each class in dataset A fall within a single cluster in dataset B | [0, 1] |
| **V-Measure** | Harmonic mean of Homogeneity and Completeness | [0, 1] |

> **Interpretation tip**: If Completeness is markedly higher than Homogeneity, it usually means multiple clusters in dataset A were **merged** into a single cluster in dataset B; conversely, if Homogeneity is markedly higher than Completeness, it usually means clusters in dataset A were **split** in dataset B. This conclusion can be further verified together with the Split/Merge event details below.

AMI relies on computing the Expected Mutual Information (EMI), using a hypergeometric-distribution-based formula, and has been optimized for large orthogroup datasets (tens of thousands of clusters) to avoid the performance bottleneck of quadratic enumeration.

### 2. Jaccard Overlap Distribution and Best Matching (`compute_og_matches` / `compute_jaccard_distribution`)

For each cluster in dataset A, find the cluster in dataset B with the **largest number of overlapping genes** as its "best match", and compute:

```text
intersection_size  = |A_cluster ∩ B_cluster|
jaccard            = |A_cluster ∩ B_cluster| / |A_cluster ∪ B_cluster|
overlap_ratio      = |A_cluster ∩ B_cluster| / |A_cluster|
```

All clusters are then binned by Jaccard value into the following intervals, and counts, percentages, and mean/median are computed:

| Interval | Meaning |
| :--- | :--- |
| Exact Match (`Jaccard = 1.0`) | Cluster members are identical on both sides |
| High Overlap (`0.9 <= Jaccard < 1.0`) | Highly similar, with only a very few gene differences |
| Moderate Overlap (`0.5 <= Jaccard < 0.9`) | Moderately similar |
| Low Overlap (`0 < Jaccard < 0.5`) | Low similarity |
| No Overlap (`Jaccard = 0.0`) | The cluster shares no genes with the other side (including the case of no best match) |

This distribution is computed in both directions: `A -> B` and `B -> A` are each counted independently (because the best-match relation is not necessarily symmetric).

### 3. Split / Merge Event Detection (`detect_split_events` / `detect_merge_events`)

Used to pinpoint **exactly which clusters split or merged**, rather than just giving a single global scalar metric:

- **Split event**: A single cluster in dataset A whose members are split across multiple clusters in dataset B;
- **Merge event**: Multiple clusters in dataset A whose members are merged into a single cluster in dataset B.

When determining events, the two thresholds `--min-split-genes` (minimum overlapping gene count) and `--min-split-ratio` (minimum overlapping fraction) filter out noise-level small fragment overlaps (for example, a cluster being misjudged as split/merged merely because of a 1-gene membership difference). Only when a source cluster is split into **2 or more** target clusters meeting the threshold (or, conversely, merged from 2 or more source clusters) is it counted as a Split/Merge event.

## 6. Output Contents

### 1. Terminal Summary (always printed)

```text
==================== Orthogroup Comparison Summary ====================
Dataset A (NWNet): 149,437 genes across 8,545 clusters
Dataset B (OrthoFinder): 152,077 genes across 8,786 clusters
Common genes: 149,437 | Evaluated genes (ignore): 149,437

[Partition Agreement Metrics]
  Adjusted Rand Index (ARI):            0.9366
  Adjusted Mutual Information (AMI):    0.9771
  Normalized Mutual Information (NMI):  0.9913
  Fowlkes-Mallows Index (FMI):          0.9375
  Homogeneity (B clusters pure w.r.t. A):  0.9860
  Completeness (A classes captured by B):  0.9967
  V-Measure:                            0.9913
  (A = Dataset A treated as reference classes, B = Dataset B treated as clusters)

[Cluster Overlap Distribution (NWNet -> OrthoFinder)]
  Exact Matches (Jaccard = 1.0):        4,985 (58.3%)
  High Overlap (0.9 <= Jaccard < 1.0):  412 (4.8%)
  Moderate Overlap (0.5 <= Jaccard < 0.9): 1,384 (16.2%)
  Low Overlap (0 < Jaccard < 0.5):      1,764 (20.6%)
  Mean / Median Jaccard:                0.7830 / 1.0000

[Granularity / Topology Differences]
  Split Events (NWNet split in OrthoFinder):   126
  Merge Events (NWNet merged in OrthoFinder):  1,163
=======================================================================
```

### 2. Detailed Report Files (generated when `-o/--output-dir` is specified)

| File | Contents |
| :--- | :--- |
| `report.md` | Full Markdown report: overview table, partition agreement metrics table (with metric explanations and Merge/Split association hints), bidirectional A→B and B→A Jaccard overlap distribution tables, Top 10 Split event details, Top 10 Merge event details |
| `summary.json` | Structured summary (basic dataset info, partition metrics, bidirectional Jaccard distribution statistics, Split/Merge event counts), for convenient automated parsing by scripts |
| `og_matches_a_to_b.tsv` | Best-match details for each cluster in A against B: `og_id_A, size_A, best_match_og_B, size_B, intersection, jaccard, overlap_ratio` |
| `split_events.tsv` | The specific split destinations of each Split event: `source_og_A, source_size, target_og_B, gene_count, fraction` |
| `merge_events.tsv` | The specific source composition of each Merge event: `target_og_B, target_size, source_og_A, gene_count, fraction` |

If the output directory already exists and is non-empty, it errors out by default and prompts you to use `-f/--force` to overwrite.

## 7. Usage Examples

### Example 1: Compare NWNet results with OrthoFinder results, terminal summary only

```bash
nwnet compare \
    -a test_ecoli_GBR_bitscore \
    -b orthofinder_wd/Results_Aug28 \
    --name-a NWNet \
    --name-b OrthoFinder
```

### Example 2: Generate a full report directory and overwrite an existing old report

```bash
nwnet compare \
    -a test_ecoli_GBR_bitscore \
    -b orthofinder_wd/Results_Aug28 \
    --name-a NWNet \
    --name-b OrthoFinder \
    -o ./comparison_report \
    -f
```

### Example 3: Compare two generic two-column-format clustering results (e.g. MMseqs2 / CD-HIT output), treating genes not covered in common as single-element clusters

```bash
nwnet compare \
    -a run_params_A/clusters.tsv \
    -b run_params_B/clusters.tsv \
    --format-a two_column_tsv \
    --format-b two_column_tsv \
    --unassigned-mode singleton \
    -o ./param_ablation_report
```

## 8. Key Points for Interpreting Results (Lessons Learned)

```text
1. ARI > 0.9 and AMI > 0.95 usually indicate that the two partitions are highly consistent on the vast majority of core clusters;
2. A median Jaccard close to 1.0 and a high Exact Match proportion indicate that conservative/single-copy core gene clusters are almost completely aligned;
3. Merge Events markedly outnumbering Split Events (or vice versa), together with the pattern of Completeness exceeding Homogeneity (or vice versa),
   can be used to judge whether one side's clustering leans toward "over-merging" or "over-splitting";
4. When low-Jaccard-overlap (<0.5) clusters are concentrated among small clusters (2-3 members), this is statistically normal boundary
   fluctuation rather than an algorithmic defect, and can be further verified in the Split/Merge event details of the report.
```

## 9. Related Code Locations

```text
nwnet/parameters.py   add_compare_arguments / compare_parameters_from_args / CompareParameters
nwnet/cli.py          Execution entry point of the compare subcommand
nwnet/compare/loader.py   File format detection and parsing (ClusterSet / load_cluster_set)
nwnet/compare/metrics.py  ARI/AMI/NMI/FMI/V-Measure and other metric implementations, Jaccard matching, Split/Merge detection
nwnet/compare/report.py   Terminal summary, Markdown report, JSON/TSV export (ComparisonResult / run_comparison)
tests/test_compare.py     Corresponding unit tests
```
