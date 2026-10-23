# NWNet `phylo` Subcommand User Guide

This document introduces in detail the functionality, input format, parameters, pipeline algorithms, output contents, and usage examples of the `nwnet phylo` subcommand, helping users quickly build a supermatrix species tree based on single-copy core ortholog genes.

## 1. Feature Overview

`nwnet phylo` is used to build a simple supermatrix species tree based on **single-copy core ortholog genes**. Typical use cases include:

```text
1. Quickly obtain a rough reference tree reflecting the phylogenetic relationships among genomes after completing Orthogroups inference with nwnet run (or other tools);
2. Besides pan-genome analysis (nwnet pan), also obtain a species tree that can be used for subsequent visualization/grouping interpretation;
3. Serve as a quick preview before more rigorous phylogenetic analysis (iqtree/raxml, bootstrap support testing, etc., planned to be implemented as a separate subroutine).
```

The design intentionally stays simple: `nwnet phylo` **only handles pipeline orchestration** (single-copy gene extraction → alignment → trimming → concatenation → tree construction), and does not re-implement the alignment/tree-building algorithms. Instead, it sequentially calls three mature third-party command-line tools to complete the core computation:

```text
1. Reuse the pan module's logic to filter out single-copy core ortholog genes from the Orthogroups results;
2. For each gene, perform multiple sequence alignment with mafft;
3. Perform quality trimming on the alignment results with trimAl;
4. Concatenate all trimmed single-gene alignments head-to-tail by genome name into a supermatrix;
5. Build an approximate maximum-likelihood tree from the supermatrix with FastTree, output in Newick format.
```

The command is registered in `nwnet/parameters.py` (parameter definition `add_phylo_arguments`) and `nwnet/cli.py` (execution logic), with the core algorithms and report generation located in the `nwnet/phylo/` package:

```text
nwnet/phylo/loader.py     Gene sequence loading, single-copy core gene filtering, amino acid/nucleotide type detection
nwnet/phylo/external.py   External tool (mafft/trimAl/FastTree) lookup and subprocess execution wrappers
nwnet/phylo/align.py      mafft alignment wrapper
nwnet/phylo/trim.py       trimAl trimming wrapper
nwnet/phylo/concat.py     Concatenate multiple gene alignments into a supermatrix, including partition coordinates
nwnet/phylo/tree.py       FastTree tree construction wrapper
nwnet/phylo/report.py     Orchestrate the whole pipeline, terminal summary / Markdown report / JSON export
```

`phylo` reuses the Orthogroups parsing logic (`PanGenomeData`) from `nwnet/pan/loader.py` and the `single_copy_core` filtering logic from `nwnet/pan/stats.py`, so the input file format and genome name inference are completely identical to `nwnet pan`/`nwnet compare`.

## 2. External Dependencies

`mafft`, `trimAl`, and `FastTree` are all **external command-line tools**, not installed via pip. Users need to install them themselves (e.g., via conda: `conda install -c bioconda mafft trimal fasttree`) and ensure they are in `PATH`, or explicitly specify the executable path (either an absolute path or a command name on PATH) via `--mafft-bin`/`--trimal-bin`/`--fasttree-bin`.

On program startup (`nwnet/phylo/external.py::find_executable`), it **checks once upfront whether these three tools are available**, and immediately gives a clear error message when any is missing (prompting to install or specify a path via `--xxx-bin`), rather than crashing only when a `subprocess` call fails mid-run. When an external command execution fails (non-zero exit code), it raises `ExternalToolError` with the last 2000 characters of stderr attached, making it easy to pinpoint which specific gene alignment/trimming/tree-building step went wrong.

## 3. Command-Line Usage

```bash
nwnet phylo \
    -i path/to/orthogroups_result \
    --fasta-dir path/to/genome_fasta_dir \
    -o ./phylo_report
```

Here `--fasta-dir` is the directory containing the raw protein (or nucleotide) FASTA files, i.e., the input directory format of `nwnet run` (one FASTA file per genome), used to extract the actual sequences of single-copy core genes.

### Parameters

| Parameter | Short | Required | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `--input` | `-i` | Yes | - | Orthogroups result path (file or directory, same format as `pan`/`compare`) |
| `--fasta-dir` | - | Yes | - | Directory containing the raw genome protein/nucleotide FASTA files, one file per genome |
| `--output-dir` | `-o` | Yes | - | Output directory (supermatrix.fasta, tree.nwk, partitions.txt, report.md, summary.json) |
| `--format` | - | No | `auto` | Input file format, options: `auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv` |
| `--genome-map` | - | No | `None` | Optional `gene_id<TAB>genome` two-column mapping file, takes precedence over automatic inference |
| `--genome-delimiter` | - | No | `_` | Delimiter used when automatically inferring genome prefixes (ignored for `orthofinder_tsv` format) |
| `--core-threshold` | - | No | `0.99` | Genome presence proportion threshold for determining Core classification (and thereby filtering single-copy core) |
| `--max-genes` | - | No | `None` (no limit) | Upper limit on the number of single-copy core genes used for tree construction; randomly sampled if exceeded |
| `--min-genes` | - | No | `4` | Minimum number of usable single-copy core genes required for tree construction; errors out if fewer |
| `--trimal-mode` | - | No | `automated1` | trimAl trimming mode: `automated1`/`gappyout`/`strict`/`strictplus`/`nogaps`/`noallgaps` |
| `--mafft-bin` | - | No | `mafft` | mafft executable path or command name on PATH |
| `--trimal-bin` | - | No | `trimal` | trimal executable path or command name on PATH |
| `--fasttree-bin` | - | No | `FastTree` | FastTree executable path or command name on PATH |
| `--threads` | - | No | `1` | Number of threads passed to mafft (`mafft --thread`), intra-gene parallelism |
| `--jobs` | - | No | `1` | Number of single-gene alignment/trimming tasks processed in parallel (cross-gene parallelism) |
| `--keep-intermediates` / `--no-keep-intermediates` | - | No | `True` | Whether to keep each gene's raw/aligned/trimmed intermediate files under `gene_alignments/` |
| `--seed` | - | No | `42` | Random seed used when `--max-genes` triggers random sampling |
| `--force` | `-f` | No | `False` | Whether to force overwrite when the output directory already exists and is non-empty |

## 4. Supported Input Formats

The path resolution, automatic format detection (`auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv`), and genome name inference for `-i/--input` all directly reuse the loading logic of `nwnet pan`/`nwnet compare` (`nwnet/pan/loader.py`). The specific format details are not repeated here; please refer to the "Supported Input Formats" section of `docs/reports/nwnet-pan-user-guide.zh.md` or `docs/reports/nwnet-compare-user-guide.zh.md`.

In the directory pointed to by `--fasta-dir`, each genome corresponds to one FASTA file (supported extensions are the same as the input of `nwnet run`, see `nwnet/initial_network/fasta.py::FASTA_EXTENSIONS`). The first whitespace-delimited field of the FASTA header is treated as the gene ID, which must exactly match the gene IDs referenced in the Orthogroups results; otherwise the orthogroup to which that gene belongs will be skipped (see "Missing Sequence Handling" below).

## 5. Pipeline Algorithms in Detail

### 1. Single-copy core gene filtering (`nwnet/pan/stats.py::compute_pan_stats`)

Reuses the pan module's statistics logic: first divides into Core/SoftCore/Shell/Cloud according to `--core-threshold`, then filters out, from the Core classification, orthogroups that appear **exactly once in every genome**, i.e., `single_copy_core`.

> **Note**: What is required here is **strict 100% presence with exactly 1 copy per genome**; approximate cores that "fill missing parts of the genome with gaps" are not accepted (even if `--core-threshold` is set to a value less than 1.0, the `single_copy_core` judgment criterion itself is still strict 100% + single copy), to avoid large stretches of gaps in the supermatrix affecting tree accuracy. If the filtered count is less than `--min-genes`, it immediately errors out and terminates (prompting to try lowering `--core-threshold` or checking the input data).

### 2. Gene sampling (`select_single_copy_genes`)

If `--max-genes` specifies an upper limit and the filtered single-copy core count exceeds that limit, a random number generator initialized with `--seed` (`random.Random`) is used to sample without replacement; the sampled results are sorted by orthogroup ID before use, ensuring reproducibility under the same `--seed`.

### 3. Sequence extraction and ID retention (`extract_gene_records`)

For each orthogroup to be used, the member genes' sequences are looked up from all sequences parsed from `--fasta-dir` (`load_gene_sequences`). **Key design**: the extraction result's key is the **raw gene ID** (e.g., `G1_0`) rather than the genome ID, so that the raw/aligned/trimmed FASTA files written to disk can be traced back to specific genes, making it easier to reuse or troubleshoot the alignment quality of a particular gene; only at the final supermatrix concatenation step (see below) is the gene ID translated to the genome ID.

If any member gene of an orthogroup cannot find its sequence in `--fasta-dir`, or the number of genomes covered by the member genes differs from the size of the deduplicated genome set (indicating the orthogroup is not strictly single-copy or has missing members), that orthogroup is skipped and counted in `n_genes_skipped`.

### 4. Sequence type detection (`detect_alphabet`)

Samples the first 20 loaded gene sequences and checks whether the characters mainly fall within the `ACGTUN` set (proportion > 90% is judged as nucleotide), thereby deciding whether mafft/FastTree should use protein or nucleotide mode (FastTree's `-nt` parameter).

### 5. Single-gene alignment + trimming (parallel, `_align_and_trim_one`)

For each usable orthogroup, independently perform:

```text
1. Write out <output-dir>/gene_alignments/<OG_ID>.raw.fasta   (header is the raw gene ID)
2. mafft --quiet --auto [--thread N] <raw.fasta> > <OG_ID>.aligned.fasta
3. trimal -in <aligned.fasta> -out <OG_ID>.trimmed.fasta -<trimal-mode> -fasta
4. Parse the trimmed alignment; if all columns are removed after trimming (empty alignment), the gene is judged as failed
```

Multiple genes are executed in parallel with a `ThreadPoolExecutor` (concurrency = `--jobs`); the number of mafft threads within a single gene is controlled by `--threads`. Failure of any gene's alignment/trimming (external tool error or empty after trimming) does not interrupt the overall pipeline, but is recorded in the `failed` list and counted in the final report's "skipped/failed" statistics; only if the number of successful genes ends up below `--min-genes` will it error out and terminate.

### 6. Supermatrix concatenation (`concatenate_alignments`)

Concatenate all successfully trimmed single-gene alignments in order after sorting by orthogroup ID:

```text
1. For each gene's alignment, use the gene_to_genome mapping to collapse the header from "raw gene ID" to "genome ID"
   (this is the only step in the whole pipeline where the gene ID -> genome ID collapse happens);
2. Verify that all sequences within the same gene have equal length (they should naturally be equal after alignment; an error is raised if not);
3. For each gene, append [the sequence for that genome, or gap padding of equal length] to the end of that genome's supermatrix string in turn;
4. Record the coordinate interval of each gene in the supermatrix (1-based, closed interval) as a partition.
```

Since single-copy core requires strict 100% presence, the scenario "a genome is missing that gene and needs gap padding" normally does not occur; the gap-padding logic mainly serves as a robustness safeguard (e.g., in extreme cases where a gene's alignment/trimming partially fails but is still kept in the concatenation list).

### 7. Tree construction (`run_fasttree`)

Directly call `FastTree` on the completed `supermatrix.fasta` (appending `-nt` for nucleotide sequences), outputting a single Newick-format tree file, with no bootstrap support calculation and no model selection.

## 6. Output Contents

### 1. Terminal summary (always printed; stage prompts + progress bar are output synchronously during the run)

During the run, prompts are output by stage (tool detection results, single-copy core count, number of loaded sequences, sequence type, supermatrix length, etc.), and the single-gene alignment/trimming stage displays a real-time progress bar (completed/total). After the run finishes, a final summary is printed:

```text
==================== Phylogenetic (Supermatrix) Analysis Summary ====================
Dataset (Orthogroups): 5 genomes

[Single-copy Core Genes]
  Single-copy core orthogroups found: 6
  Selected for tree building:         6
  Used (successfully aligned/trimmed): 6
  Skipped/failed:                      0

[Supermatrix]
  Sequence type: protein
  trimAl mode: automated1
  Alignment length: 480 columns
  Output: /path/to/output/supermatrix.fasta

[Tree]
  FastTree Newick output: /path/to/output/tree.nwk
=======================================================================================
```

If there are skipped/failed orthogroups, a `[Skipped Orthogroups]` section is appended at the end of the summary, listing the first 10 IDs (with `+N more` shown for the excess).

### 2. Output files (written to `-o/--output-dir`)

| File/Directory | Content |
| :--- | :--- |
| `report.md` | Complete Markdown report: dataset overview, single-copy core filtering statistics, supermatrix construction description, Newick tree text, and (if any) the list of skipped orthogroups |
| `summary.json` | Structured summary: genome list, gene count statistics for each stage, supermatrix length, sequence type, partition coordinate table, file paths, for easy script-based automated parsing |
| `supermatrix.fasta` | The concatenated supermatrix (one sequence per genome, header is the genome ID) |
| `partitions.txt` | Coordinate interval of each gene in the supermatrix, four columns: `cluster_id  start  end  length` (1-based, closed interval) |
| `tree.nwk` | The Newick-format species tree output by FastTree |
| `gene_alignments/*.raw.fasta` | Raw sequences of each gene (header is the raw gene ID), generated when `--keep-intermediates` |
| `gene_alignments/*.aligned.fasta` | mafft alignment results (header still the raw gene ID) |
| `gene_alignments/*.trimmed.fasta` | trimAl trimming results (header still the raw gene ID), the final input used for supermatrix concatenation |

By default `--keep-intermediates` is true, keeping the `gene_alignments/` directory to facilitate troubleshooting a gene's alignment/trimming quality; set `--no-keep-intermediates` to automatically delete that directory after tree construction. If the output directory already exists and is non-empty, it errors out by default and prompts to use `-f/--force` to overwrite.

## 7. Usage Examples

### Example 1: Most basic usage with default parameters

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report
```

### Example 2: Limit gene count and enable parallel acceleration

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report \
    --max-genes 100 \
    --jobs 8 \
    --threads 2 \
    -f
```

### Example 3: Explicitly specify external tool paths (e.g., tools installed in a separate conda environment)

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report \
    --mafft-bin /opt/miniconda3/envs/orthofinder2/bin/mafft \
    --trimal-bin /opt/miniconda3/envs/orthofinder2/bin/trimal \
    --fasttree-bin /opt/miniconda3/envs/orthofinder2/bin/FastTree
```

### Example 4: Fallback strategy when the number of core genes is insufficient

If the number of single-copy core genes is too few under the default `--core-threshold 0.99`, you can appropriately lower the threshold to relax the Core classification judgment (but single-copy still requires strict 100% presence), or, when the genomes in the dataset differ substantially, check the input data for quality issues:

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report \
    --core-threshold 0.95 \
    --min-genes 10
```

## 8. Design Trade-offs

```text
1. Only single-copy core genes that appear exactly once in every genome (strict 100% coverage) are required;
   partial absence followed by gap filling is not accepted, to avoid large stretches of gaps in the supermatrix
   affecting tree accuracy;
2. The raw/aligned/trimmed FASTA of each single gene always keeps the raw gene ID, and only collapses to
   the genome ID at the supermatrix concatenation step, making it easier to reuse single-gene alignment files
   or troubleshoot the alignment quality of a particular gene;
3. Complex features such as model selection, bootstrap support testing, and multi-gene tree consistency
   analysis (gene tree - species tree reconciliation) are not implemented, only the shortest path of
   "alignment -> trimming -> concatenation -> tree construction";
4. If more rigorous phylogenetic analysis is needed later (e.g., calling iqtree/raxml, support testing,
   species tree/gene tree reconciliation, presence/absence-based gene content trees, etc.), it is planned to
   be implemented as a separate subroutine, rather than piling more complexity within the phylo scope.
```

## 9. Relevant Code Locations

```text
nwnet/parameters.py       add_phylo_arguments / phylo_parameters_from_args / PhyloParameters
nwnet/cli.py               Execution entry point of the phylo subcommand
nwnet/phylo/loader.py      Gene sequence loading (load_gene_sequences), single-copy gene sampling
                           (select_single_copy_genes), sequence extraction (extract_gene_records),
                           sequence type detection (detect_alphabet)
nwnet/phylo/external.py    External tool lookup (find_executable) and subprocess execution wrapper (run_command),
                           ExternalToolError
nwnet/phylo/align.py       mafft alignment wrapper (run_mafft), FASTA writing (write_fasta)
nwnet/phylo/trim.py        trimAl trimming wrapper (run_trimal)
nwnet/phylo/concat.py      Concatenate multiple gene alignments into a supermatrix (concatenate_alignments),
                           GenePartition, alignment parsing (parse_alignment)
nwnet/phylo/tree.py        FastTree tree construction wrapper (run_fasttree)
nwnet/phylo/report.py      Orchestrate the whole pipeline (run_phylo_analysis), terminal summary
                           (format_terminal_summary), Markdown/JSON report
                           (generate_markdown_report / write_phylo_reports), PhyloResult
tests/test_phylo.py        Corresponding unit tests (including end-to-end integration tests using real mafft/trimAl/FastTree)
```
