# NWNet Complete Documentation

This document summarizes NWNet's current complete pipeline, module functions, input/output files, key parameters, and operational notes. NWNet's goal is: take protein FASTA files organized by genome as input, and output orthogroup homologous-cluster results.

## 1. Overall Goal

NWNet is an orthology inference pipeline based on small-world network sampling and network clustering.

Input:

```text
A directory in which each FASTA file represents one genome;
each FASTA file contains multiple protein sequences from that genome.
```

Output:

```text
Orthogroups/Orthogroups.txt
Orthogroups/Summary.txt
Orthogroups/Singlecopy.csv
Orthogroups/UnassignedGenes.txt
Orthogroups/Orthogroups.GeneCount.tsv
Orthogroups/SoftCore_Rescued.tsv
Orthogroups/OutputStats.json
Optional: Orthogroups/Benchmark/ortholog_pairs.tsv
```

Overall pipeline:

```text
protein FASTA files
  -> Stage 1 initial similarity network construction
  -> Stage 2 network optimization
  -> Stage 3 MCL / Adaptive MCL clustering
  -> Stage 4 orthogroup result output
```

## 2. Installation and Dependencies

Python version:

```text
Python >= 3.10
```

Python dependencies:

```text
igraph>=0.11
```

External tools:

```text
DIAMOND    default alignment tool
BLASTP     optional alignment tool
MCL        clustering tool, checked at the start of the pipeline in both global and adaptive modes
```

Installation:

```bash
cd /path/to/NWNet
pip install -e .
```

Command-line entry point after installation:

```bash
nwnet run --help
```

## 3. Basic Run Command

The most common way to run:

```bash
nwnet run \
  --input-dir /path/to/faa \
  --output-dir /path/to/result \
  --threads 32
```

Test command using the GBR network method and global MCL:

```bash
nwnet run \
  --input-dir /path/to/faa \
  --output-dir /path/to/result_gbr_global \
  --threads 32 \
  --network-method GBR \
  --mcl-mode global \
  --inflation 1.2
```

If final results already exist in the output directory:

```text
<output_dir>/Orthogroups/
```

and that directory already contains result files, the program stops at the start of the pipeline and prompts the user to switch to a new output directory or explicitly add:

```bash
--force
```

This avoids unintentionally reusing or overwriting already-completed final results.

## 4. Input FASTA Rules

### 4.1 Genome Organization

Each FASTA file in the input directory represents one genome.

Example:

```text
faa/
  GCA_002494365.2.faa
  GCA_002741275.1.faa
  GCA_002945135.3.faa
```

### 4.2 Ordinary genome_id|gene_id Format

If the FASTA header uses:

```text
>GCA_002494365.2|ORF_00008 unannotated protein
```

then the protein_id is kept as:

```text
GCA_002494365.2|ORF_00008
```

That is, both the genome name and the protein name are kept, avoiding collisions of `ORF_00008` across different genomes.

### 4.3 UniProt Format

If the FASTA header uses:

```text
>sp|P14835|PSBH_SYNY3 Photosystem II reaction center protein H
```

the program recognizes the UniProt-style ID and uses the accession:

```text
P14835
```

In this case, genome_id comes from the filename with the extension removed, for example:

```text
UP000000425_122586.fasta -> UP000000425_122586
```

This rule is adaptive: the ordinary `genome_id|gene_id` format keeps the full ID, while the UniProt format outputs the accession.

### 4.4 Keeping Original IDs (`--keep-original-ids`)

By default, if the IDs in a FASTA file have no `|` genome prefix, NWNet rewrites each ID as `<file_stem>|<original_id>`.

With `--keep-original-ids` (default off), original IDs are kept unchanged as long as they are globally unique across all input files. If any duplicate ID exists, NWNet logs a message and falls back to the default `<file_stem>|<id>` rewriting for all files. UniProt `sp|`/`tr|` IDs still use the accession.

Because the genome can then no longer be inferred from the ID prefix, Stage 1 also writes `intermediates/initial_network/mappings/genome_map.tsv` (columns `protein_id`, `genome_id`). When running `nwnet pan` on such results, pass it with `--genome-map`. `nwnet phylo` matches full IDs first and is unaffected.

## 5. Overall Directory Structure

After a successful complete run, the program keeps the intermediate directories by default for easy inspection, reuse, and resumption. All intermediate files are placed under `intermediates/`; the final results are still placed directly under `Orthogroups/`:

```text
output/
  nwnet.log
  intermediates/
    mappings/
      genomes.tsv
      proteins.tsv
      protein_sequences.faa
      genome_fastas/

    genome_network/
      genome_edges.tsv
      genome_network_metrics.json

    alignments/
      databases/
      0__1/
        raw_hits.tsv
        hits.tsv
        status.json
      unassigned_makeup/
        hits.tsv
        status.json

    manifests/
      comparison_jobs.tsv

    initial_network/
      initial_protein_network.tsv

    network_optimization/
      base_network.tsv
      optimized_network.tsv
      representatives.tsv
      representatives.faa
      representative_hits.tsv
      representative_alignment/
      cc_pair_alignments/
      cc_fastas/
      cc_databases/
      _stage_runner/
      metrics/
        connected_components.tsv
        meta_components.tsv
        network_optimization_metrics.json

    mcl/
      global/
        input_network.tsv
        clusters.tsv
        mcl_params.json
      adaptive/
        clusters.tsv
        mcl_params.json
        post_mcl_merges.tsv
      adaptive_cc_edges/
      adaptive_jobs/
      _stage_runner/
      metrics/
        adaptive_cc_metrics.tsv
        mcl_metrics.json

    orthogroups/
      softcore_rescue/
        softcore_queries.faa
        softcore_representatives.faa
        raw_hits.tsv

  Orthogroups/
    Orthogroups.txt
    Summary.txt
    Singlecopy.csv
    UnassignedGenes.txt
    Orthogroups.GeneCount.tsv
    SoftCore_Rescued.tsv
    OutputStats.json
    Benchmark/
      ortholog_pairs.tsv
```

`SoftCore_Rescued.tsv` is only written when the SoftCore rescue step (see 10.9) actually rescues at least one protein.

If you add at runtime:

```bash
--clean-intermediates
```

then after a successful run the `intermediates/` directory is deleted, keeping only `Orthogroups/` and `nwnet.log`:

```text
output/
  nwnet.log
  Orthogroups/
    Orthogroups.txt
    Summary.txt
    Singlecopy.csv
    UnassignedGenes.txt
    Orthogroups.GeneCount.tsv
    SoftCore_Rescued.tsv
    OutputStats.json
    Benchmark/
      ortholog_pairs.tsv
```

## 6. Stage 0: Overall Pipeline and Preflight Checks

Related files:

```text
nwnet/cli.py
nwnet/pipeline.py
nwnet/preflight.py
nwnet/parameters.py
```

Functions:

1. Parse command-line arguments and validate their numeric ranges (invalid values abort immediately with an `ERROR: ...` message, before anything is written).
2. Validate the input FASTA directory, then configure `nwnet.log`.
3. Check whether the final-result directory already exists.
4. Check the input directory again and the external tools required by this run.
5. Execute the four stages in sequence.
6. Stage 2 network optimization and Stage 3 MCL are executed by internal subprocesses by default; after a subprocess finishes, the operating system reclaims that stage's Python heap memory, and the parent process only reads a very small summary JSON.
7. Output the elapsed time of each stage and the total elapsed time.

Preflight checks:

```text
--input-dir             -> must exist and contain at least two .faa/.fa/.fasta files
--align-method diamond  -> checks diamond
--align-method blastp   -> checks blastp and makeblastdb
any mcl mode            -> checks mcl
adaptive MCL large-CC analysis -> requires Python igraph
```

The input-directory check also runs before `nwnet.log` is created, so a missing or
almost-empty input directory does not leave an empty output directory behind.

Screen output is also written to:

```text
output/nwnet.log
```

## 7. Stage 1: Initial Similarity Network Construction

Related directories:

```text
nwnet/initial_network/
nwnet/alignment/
```

Main input:

```text
--input-dir <fasta_dir>
```

Main output:

```text
output/intermediates/initial_network/initial_protein_network.tsv
```

### 7.1 Mapping Tables

The program maps protein IDs to integer IDs; subsequent network files use only integer IDs to save memory.

Output files:

```text
output/intermediates/mappings/genomes.tsv
output/intermediates/mappings/proteins.tsv
output/intermediates/mappings/protein_sequences.faa
```

`proteins.tsv` fields:

```text
protein_index
protein_id
genome_index
genome_id
local_protein_id
```

`protein_sequences.faa` is the sequence-index file used later for representative-sequence extraction and CC FASTA generation.

### 7.2 Small-world Genome Network

Stage 1 does not align every pair of genomes against each other; instead, it first builds a Newman-Watts-Strogatz small-world network with genomes as nodes.

Parameters:

```text
--k       default n/4; if not even, k+1 is adjusted to even where feasible
--p       default 0.2
--seed    default 42; seeds both the small-world graph and Louvain community detection
```

Output:

```text
output/genome_network/genome_edges.tsv
output/genome_network/genome_network_metrics.json
```

The screen and log output:

```text
node count
edge count
whether connected
number of connected components
average path length
average clustering coefficient
```

The program does not force the small-world network to be connected; users can control this by adjusting `k` and `p`.

### 7.3 Genome Pairwise Comparisons

Each genome edge in the small-world network is expanded into two directed alignment jobs:

```text
genome A -> genome B
genome B -> genome A
```

Alignment tools:

```text
--align-method diamond   default
--align-method blastp
```

When DIAMOND is used, its sensitivity is controlled separately:

```text
--diamond-mode fast             DIAMOND default mode, no sensitivity flag is passed, default
--diamond-mode mid-sensitive    passes --mid-sensitive
--diamond-mode sensitive        passes --sensitive
--diamond-mode more-sensitive   passes --more-sensitive
```

Higher sensitivity recovers more remote homologs at the cost of runtime. The mode
is part of the job signature, so changing it invalidates completed alignment jobs
and they are recomputed on the next run. The parameter has no effect when
`--align-method blastp` is used.

The number of subject hits reported per query is capped for both backends:

```text
--max-target-seqs 500   default, passed as DIAMOND --max-target-seqs / blastp -max_target_seqs
```

This cap applies to every alignment the pipeline performs (Stage 1, the orphan-protein
makeup search, Stage 2 cross-CC bridging, and the Stage 4 SoftCore rescue). The default
of 500 is ample for datasets of a few hundred genomes; with thousands of closely related
genomes a single protein may have more than 500 genuine homologs, in which case true
orthologs can be truncated away and the value should be raised. It is part of the job
signature, so changing it invalidates completed alignment jobs.

Backend differences beyond sensitivity:

```text
diamond   subject databases are built once per genome and reused by every job
blastp    each job builds its own BLAST database in the job directory
```

This asymmetry is deliberate rather than an oversight. Building a database is three
orders of magnitude cheaper than searching it (for a 4,000-protein genome `makeblastdb`
takes about 0.03 s while one blastp search takes about 13 s), so caching BLAST databases
would save roughly 3% of Stage 1. The reason to prefer DIAMOND is the search itself: on a
6-genome by 800-protein benchmark blastp was about 3.2 times slower than DIAMOND in
`--more-sensitive` mode. Use `--align-method blastp` when DIAMOND is unavailable or when
you need BLAST-identical statistics, not for large datasets.

A cached database is reused only when a `<database>.status.json` sidecar written next to it
records a signature matching the subject it was built from: the SHA-256 of the subject FASTA for
the genome databases of Stage 1 and the orphan make-up database, and the node signature of the
component for the Stage 2 connected-component databases. One mechanism covers all three, so
editing an input FASTA always rebuilds the affected databases and no timestamp comparison can
silently reuse a stale one. `--force` rebuilds them unconditionally.

Parallelization strategy:

```text
--threads gives the total thread count
the program automatically splits parallel_jobs and threads_per_job
per-job thread count is at least 1, and at most 4 by default
```

For cross-CC all-to-all edge-filling jobs, the per-job thread count is fixed to 1 to increase the number of parallel jobs.

While alignment jobs are running, finished genome pairs are filtered into network edges
concurrently:

```text
--rbh-parallel-jobs   number of completed genome pairs filtered at once, default half of --threads
```

Raising it shortens the tail of Stage 1 on many-genome datasets; lowering it to 1 makes
Stage 1 use less memory.

### 7.3.1 Orphan-protein Makeup Alignment

The small-world genome graph only compares a subset of genome pairs, so a protein can end
up without a single hit simply because its true homologs live in genomes it was never
compared against. After the genome-pair jobs finish, NWNet therefore collects every protein
that appears in no retained hit and aligns those orphans against all protein sequences:

```text
--unassigned-makeup      perform the makeup alignment, default
--no-unassigned-makeup   skip it
```

Output and resume state:

```text
output/intermediates/alignments/unassigned_makeup/hits.tsv
output/intermediates/alignments/unassigned_makeup/status.json
```

The makeup hits are merged into the initial network together with the genome-pair hits and
obey the same `--min-identity` / `--min-coverage` / `--max-evalue` filters. The step is
resumable and is skipped automatically when no orphan protein exists. Disabling it makes
Stage 1 faster but typically leaves more genes in `UnassignedGenes.txt`.

### 7.4 Hit Filtering and Weighting

Default filtering:

```text
--min-identity 20.0
--min-coverage 0.5
--max-evalue 1e-5
```

A hit is retained only when all these conditions are satisfied simultaneously.

Edge weighting strategies:

```text
--weighting identity             weight = identity / 100
--weighting bitscore             weight = bitscore
--weighting evalue               weight = -log10(evalue)
--weighting normbitscore  weight = length- and genome-pair-bias-corrected bitscore
```

Default:

```text
normbitscore
```

### 7.5 Resume

Each genome pairwise-comparison job outputs:

```text
output/intermediates/alignments/<source>__<target>/
  raw_hits.tsv
  hits.tsv
  status.json
```

When reusing a completed job, the following are checked:

```text
job_id
query_genome_index
subject_genome_index
query_genome_id
subject_genome_id
align_method
filter parameters
weighting parameters
whether hits.tsv exists
whether status.json is done
```

If `--force` is added, completed jobs are forced to re-run.

### 7.6 Initial Network File

```text
output/intermediates/initial_network/initial_protein_network.tsv
```

Fields:

```text
source_protein_index
target_protein_index
weight
identity
coverage
evalue
bitscore
```

This file still retains the directed hit information; the RBH / GBR method in Stage 2 needs the direction information.

When generating this file, the program reads the `hits.tsv` of each completed alignment job one by one and writes directly to the initial network, keeping only the cumulative edge count instead of first merging all hits into a complete Python list, thereby reducing the peak memory at the end of Stage 1.

## 8. Stage 2: Network Optimization

Related directory:

```text
nwnet/network_optimization/
```

Main inputs:

```text
output/intermediates/initial_network/initial_protein_network.tsv
output/intermediates/mappings/proteins.tsv
output/intermediates/mappings/protein_sequences.faa
```

Main output:

```text
output/intermediates/network_optimization/optimized_network.tsv
```

### 8.1 Base Network Methods

Parameters:

```text
--network-method RBH
--network-method cutoff
--network-method GBR
--network-method GBR_MAD
```

Default:

```text
RBH
```

### 8.2 RBH

Rules:

1. For each query protein, find the best hit separately per target genome.
2. All hits tied at the highest weight are kept as best hits.
3. A protein pair is retained only when `A -> B` and `B -> A` are each other's best hit.
4. Finally merge into undirected edges; for duplicate directions, keep the maximum weight.

### 8.3 Cutoff

Rule:

```text
keep all edges with weight >= --min-weight
```

Default:

```text
--min-weight 0.2
```

### 8.4 GBR

GBR uses the dynamic-threshold idea similar to OrthoFinder's `ConnectAllBetterThanAnOrtholog`.

Rules:

1. First determine the true RBH from the directed hits.
2. For each query protein, take the lowest `weight` among all its RBH hits as that query's dynamic threshold.
3. Keep all hits of that query with `weight >= query_threshold`.
4. If the query has no RBH, use its best external hit plus a tiny value as the threshold, to avoid connecting edges based on a one-way best hit alone.
5. Finally merge into undirected edges.

The current GBR reuses the Stage 1 `weight` field. To get closer to OrthoFinder's bitscore approach, you can test:

```text
--weighting bitscore
```

GBR_MAD is a variant of GBR that uses a robust median/MAD fallback threshold for queries without any RBH.

### 8.5 Connected Components

After the base network is generated, the program uses Union-Find by default to partition connected components, reducing the memory footprint of the CC-partitioning phase.

Output:

```text
output/intermediates/network_optimization/metrics/connected_components.tsv
```

Fields:

```text
cc_id
protein_count
edge_count
```

### 8.6 Representative Sequence Selection

CCs smaller than the threshold do not select representatives:

```text
--min-cc-size-for-representatives 5
```

Number of representatives:

```text
ceil(sqrt(CC_size))
```

and limited to:

```text
--min-representatives to --max-representatives
```

Default:

```text
--min-representatives 1
--max-representatives 5
```

Raising `--min-representatives` forces small CCs to contribute more than the
`ceil(sqrt(CC_size))` representatives they would otherwise get; the count is still capped by
the CC size and by `--max-representatives`, which must not be smaller than
`--min-representatives`.

Selection rules:

1. Compute the weighted degree of each node within the CC.
2. Sort by weighted degree from high to low.
3. Group by layer, and select the highest-weighted-degree node in each layer.
4. On ties, choose the smaller protein_index to keep results reproducible.

Output:

```text
output/intermediates/network_optimization/representatives.tsv
output/intermediates/network_optimization/representatives.faa
```

### 8.7 Cross-CC Edge Filling via Representative Sequences

All representative sequences are aligned together.

Only hits from different CCs are retained.

If two representative sequences pass the thresholds, an edge is added between these two representative proteins.

Output:

```text
output/intermediates/network_optimization/representative_hits.tsv
```

### 8.8 Meta-component and Cross-CC all-to-all

After representative-sequence edge filling, the program builds the CC meta-graph.

Skip:

```text
--skip-largest-meta-components 3
--max-meta-component-protein-count 5000
```

It then performs cross-CC all-to-all only for CC pairs directly supported by representative sequences, no longer expanding all pairwise combinations of CCs within the same meta-component.

Output:

```text
output/intermediates/network_optimization/cc_pair_alignments/
output/intermediates/network_optimization/cc_fastas/
output/intermediates/network_optimization/cc_databases/
```

This step uses undirected-network logic; the edge-filling results are ultimately merged as undirected edges, so no additional bidirectional duplicate alignment is needed.

### 8.8.1 Stage 2 Performance and Memory Optimizations

Stage 2 has already implemented several speedups and memory reductions for large datasets:

- During `RBH / GBR` filtering, a `protein_index -> genome_index` mapping is built first, avoiding repeated object-attribute lookups in very large edge tables.
- `initial_protein_network.tsv` is scanned in multiple streaming passes; counting edges, building the RBH/GBR best-hit index, and the final filtering all iterate over the file, instead of keeping the full initial edge table resident as `initial_edges`.
- Best-hit records no longer use a default dict that auto-creates empty sets, reducing spurious object allocations.
- Connected components use Union-Find, and the CC partitioning no longer constructs full adjacency sets; Jaccard is computed per connected component of the final undirected network, constructing a sorted adjacency list for only one CC at a time.
- Cross-CC all-to-all jobs construct the `genome_index` mapping only once and reuse it.
- High-frequency record objects use `slots`, reducing the extra memory of each edge object, hit object, and protein object.
- The Stage 2 filtered base edge table uses the lightweight `WeightedEdge(source, target, weight)`, no longer carrying identity, coverage, evalue, and bitscore, which are unused by subsequent optimization.
- When deciding which edges to retain, `RBH / GBR` directly maintains an undirected max-weight table, instead of first constructing a complete retained-edge list and then deduplicating it a second time, reducing peak memory during the base-network filtering stage.
- The `RBH / GBR` best-hit index and the undirected-edge deduplication index use packed integer keys instead of `(source, target)` tuples as dictionary keys; this does not change results, only reduces memory for high-frequency key objects.
- The `cutoff` method enters undirected deduplication directly as a generator, avoiding the construction of an extra temporary filtered list.
- `deduplicated_edge_count` was a purely statistical metric that did not affect the network construction result; it has now been removed to avoid maintaining a large-scale undirected edge set for a single metric.
- After base-network filtering, a `base_network.tsv` checkpoint is written first, and subsequent steps read that file on demand; Stage 2 no longer holds the large base-network list long-term via a function return value.
- Large edge tables are released immediately once no longer needed; Jaccard replaces entries in the same edge table one by one and releases temporary adjacency structures per CC, avoiding keeping an extra full copy.
- Writing the optimized network and the MCL input network uses in-place sorting, reducing the temporary full lists produced by `sorted(...)`.
- After large objects are deleted, a unified memory-release function is called: it first runs Python GC and, on Linux/glibc, then attempts `malloc_trim(0)` so that freed memory is returned to the operating system sooner.

These optimizations do not change results; they only reduce Python-layer overhead and peak memory.

### 8.9 Jaccard Weight Optimization

After edge filling completes, a Jaccard weight refinement is applied to each edge:

```text
final_weight = base_weight * (1 + jaccard)
```

where:

```text
jaccard = number of common neighbors of u and v / number of all neighbors of u and v
```

No additional normalization is currently applied; the refined weight is used directly.

This step is **disabled by default**. Add `--jaccard-update` to enable it. When disabled, the merged edge weights are written to `optimized_network.tsv` as-is.

Jaccard is computed per connected component of the final undirected network. There are no edges between different CCs, so the neighbors of the two endpoint nodes of an edge can only fall within the same CC; block-wise computation does not change the Jaccard value, but avoids constructing the whole-network adjacency structure at once.

Final output:

```text
output/intermediates/network_optimization/optimized_network.tsv
```

Fields:

```text
source_protein_index
target_protein_index
final_weight
```

### 8.10 Network Optimization Metrics

```text
output/intermediates/network_optimization/metrics/network_optimization_metrics.json
```

Includes:

```text
network_method
input_edge_count
base_edge_count
base_cc_count
skipped_small_cc_count
representative_count
representative_edge_count
meta_component_count
skipped_meta_component_count
cc_pair_job_count
cc_pair_added_edge_count
optimized_edge_count
optimized_weight_min
optimized_weight_max
```

## 9. Stage 3: MCL Clustering

Related directory:

```text
nwnet/mcl/
```

Main input:

```text
output/intermediates/network_optimization/optimized_network.tsv
```

Main output:

```text
output/intermediates/mcl/<mcl_mode>/clusters.tsv
```

Fields:

```text
cluster_id
protein_index
```

### 9.1 Global MCL

Parameters:

```text
--mcl-mode global
--inflation 1.2
```

Global MCL hands the entire optimized network directly to MCL for clustering. To reduce memory pressure, global mode does not read the complete `optimized_network.tsv` into a Python list of edge objects; instead, it streams out the MCL abc input file:

```text
output/intermediates/mcl/global/input_network.tsv
```

The program then passes that abc file directly to the external `mcl --abc`.

Adaptive MCL needs to analyze CC structure in Python, but does not read the complete optimized-network edge table into memory at once. The program streams over `optimized_network.tsv`: the first pass partitions CCs using Union-Find, and the second pass writes only the internal edges of large CCs to separate `.abc` shards; the Louvain decision reads only the current CC shard, and external MCL also uses that `.abc` file directly.

MCL thread count:

```text
--threads
```

That is, global MCL uses the total thread count as the MCL thread count.

Output:

```text
output/intermediates/mcl/global/clusters.tsv
output/intermediates/mcl/global/input_network.tsv
output/intermediates/mcl/global/mcl_params.json
```

### 9.2 Adaptive MCL

Default:

```text
--mcl-mode adaptive
```

Adaptive MCL first streams over `optimized_network.tsv` to partition connected components.

Small CCs are output directly as a single cluster:

```text
--min-cc-size-for-adaptive-mcl 10
```

Before any Louvain analysis, a CC that already looks like a single-copy core family is
exempted from splitting (`core_single_copy_override`): if it covers a large enough fraction
of all genomes and most of the covered genomes contribute exactly one copy, Louvain is
skipped and the default inflation is used.

```text
--genome-coverage-threshold 0.9   minimum fraction of genomes the CC must cover
--single-copy-threshold 0.9       minimum fraction of covered genomes with exactly one copy
```

Lowering either threshold protects more families from being split; raising them to a value
above 1.0 effectively disables the override.

All remaining large CCs undergo Louvain modularity analysis.

If:

```text
Q < --modularity-threshold
```

then the default inflation is used:

```text
--inflation 1.2
```

If:

```text
Q >= --modularity-threshold
```

then adaptive inflation is used.

Default modularity threshold:

```text
--modularity-threshold 0.3
```

### 9.3 Adaptive Inflation and Post-MCL Validation

#### 9.3.1 Copy-number-ratio-driven Adaptive Inflation
Adaptive MCL uses a **Louvain modularity gate + genome average copy ratio ($\bar{C}$)** cooperative decision model:

Let the connected component contain $|V|$ proteins, covering $N_{\text{cov}}$ genomes, and compute the average copy number $\bar{C} = \frac{|V|}{N_{\text{cov}}}$:
$$I(\bar{C}) = I_{\min} + (I_{\max} - I_{\min}) \times \min\left(1.0, \max\left(0.0, \frac{\bar{C} - 1.0}{C_{\text{threshold}} - 1.0}\right)\right)$$

Default parameters:

```text
--inflation-min 1.2
--inflation-max 1.5
--copy-number-threshold 2.0
```

Meaning:

```text
single-copy core dominant (C <= 1.0) -> inflation = 1.20, gently protect against splitting
severe multi-copy expansion (C >= 2.0) -> inflation = 1.50, strengthen splitting to separate paralogs
moderate copy ratio (1.0 < C < 2.0) -> linear adaptive interpolation between 1.20 and 1.50
```

#### 9.3.2 Post-MCL Topological and Genome-profile Validation Mechanism (Refinement & Merge-Back)
To fully eliminate MCL's mechanical splitting and over-splitting at local weak bottlenecks, Stage 3 performs post-hoc validation after clustering each CC:
1. **Relative topological connectivity validation**: compute the geometric-mean relative connectivity strength $\text{Connectivity}(C_i, C_j)$ between subcluster pairs, and trigger a merge when it reaches `--post-mcl-min-connectivity` (default 0.50);
2. **Genome presence-profile cooperative validation**: trigger a merge when the species-distribution Jaccard similarity reaches `--post-mcl-min-genome-jaccard` (default 0.80) and a base connection is retained;
3. **Audit-detail persistence**: merge records are written to `output/intermediates/mcl/adaptive/post_mcl_merges.tsv`.

### 9.4 Adaptive MCL Output

```text
output/intermediates/mcl/adaptive/clusters.tsv
output/intermediates/mcl/adaptive/mcl_params.json
output/intermediates/mcl/adaptive/post_mcl_merges.tsv
output/intermediates/mcl/adaptive_cc_edges/
output/intermediates/mcl/adaptive_jobs/
output/intermediates/mcl/_stage_runner/
output/intermediates/mcl/metrics/adaptive_cc_metrics.tsv
output/intermediates/mcl/metrics/mcl_metrics.json
```

`output/intermediates/mcl/adaptive_jobs/cc_<cc_id>/status.json` is used for adaptive MCL resume. When reusing cache, the following are validated together:

```text
cc_id
node_signature
edge_signature
parameters
whether clusters.tsv exists
whether status is done
```

Here `node_signature` corresponds to the current CC's protein index set, `edge_signature` corresponds to the current CC's internal edges and edge weights, and `parameters` corresponds to the parameters that affect the MCL output. Caches left by older versions or older parameters are automatically recomputed if their signatures do not match; they are not merged directly into the current `clusters.tsv`.

`adaptive_cc_metrics.tsv` fields:

```text
cc_id
protein_count
edge_count
density
modularity
community_count
inflation
mcl_action
```

`mcl_action` can be:

```text
skip_small_cc
core_single_copy_override
default_inflation
adaptive_inflation
```

## 10. Stage 4: Orthogroup Result Output

Related directory:

```text
nwnet/orthogroups/
```

Main inputs:

```text
output/intermediates/mcl/<mcl_mode>/clusters.tsv
output/intermediates/mappings/genomes.tsv
output/intermediates/mappings/proteins.tsv
```

When Stage 4 reads `proteins.tsv`, it keeps only the `protein_index`, `protein_id`, and `genome_index` needed for output, and no longer keeps `genome_id` and `local_protein_id` resident for every protein. The genome column names still come from `genomes.tsv`.

Output directory:

```text
output/Orthogroups/
```

### 10.1 OG Numbering and Sorting

The main Orthogroups keep only multi-gene clusters.

Sorting rules:

1. Sort by cluster size in descending order.
2. For equal sizes, sort by original cluster_id in ascending order.
3. Renumber as `OG0000000`, `OG0000001`, and so on.

Gene ordering within an OG:

1. By genome_index in ascending order.
2. Within the same genome, by protein_index in ascending order.

### 10.2 Orthogroups.txt

```text
output/Orthogroups/Orthogroups.txt
```

Format:

```text
OG0000000: geneA geneB geneC
```

Example:

```text
OG0000000: GCA_000599645.1|ORF_00001 GCA_000662395.1|ORF_00003
```

### 10.3 Summary.txt

```text
output/Orthogroups/Summary.txt
```

Fields:

```text
Type
Coverage
OrthogroupCount
```

Classification rules:

```text
Core      >=99%
SoftCore  >=95% and <99%
Shell     >=15% and <95%
Cloud     <15%
```

This counts the number of OGs in each category that satisfy the corresponding coverage fraction.

### 10.4 Singlecopy.csv

```text
output/Orthogroups/Singlecopy.csv
```

If an OG has exactly one gene in every genome, it is included in the single-copy list.

### 10.5 UnassignedGenes.txt

```text
output/Orthogroups/UnassignedGenes.txt
```

Includes:

```text
proteins that do not appear in clusters.tsv
proteins that appear in clusters.tsv but belong to a cluster with only 1 member
```

This behavior follows OrthoFinder: the main `Orthogroups.txt` keeps only multi-gene clusters, and single-gene clusters are reported separately as unassigned genes.

### 10.6 Orthogroups.GeneCount.tsv

```text
output/Orthogroups/Orthogroups.GeneCount.tsv
```

Format:

```text
Orthogroup    Genome1    Genome2    Genome3    Total
OG0000000     1          1          1          3
OG0000001     2          0          1          3
```

### 10.7 OutputStats.json

```text
output/Orthogroups/OutputStats.json
```

Includes:

```text
genome_count
protein_count
mcl_cluster_count
orthogroup_count
unassigned_gene_count
core_orthogroup_count
softcore_orthogroup_count
shell_orthogroup_count
cloud_orthogroup_count
singlecopy_orthogroup_count
softcore_rescued_count
benchmark_export
benchmark_pair_count
```

`softcore_rescued_count` is the number of proteins moved into a candidate core cluster by the
SoftCore rescue described in section 10.9. It is 0 when `--no-softcore-rescue` is used or when
no candidate was rescued.

### 10.8 Benchmark Pairwise Output

Parameter:

```text
--benchmark-export pairwise
```

Output:

```text
output/Orthogroups/Benchmark/ortholog_pairs.tsv
```

Format:

```text
proteinA<TAB>proteinB
```

No header.

Only protein pairs from different genomes are output; paralog pairs within the same genome are not output.

### 10.9 SoftCore Targeted Representative Rescue

A cluster that covers almost every genome in single copy, yet misses one or a few genomes, is
usually a true core family whose remaining members were lost by the upstream filters (a weak
hit below the thresholds, a genome pair the small-world graph never compared, or an MCL split).
Before the orthogroups are numbered and written, Stage 4 therefore performs one targeted
alignment round that tries to close such clusters. It is enabled by default:

```text
--softcore-rescue      perform the rescue, default
--no-softcore-rescue   skip it
```

Procedure:

1. **Candidate selection.** A cluster qualifies when its genome coverage lies in the SoftCore
   window `[--softcore-coverage-threshold, 0.99)`, the fraction of covered genomes with exactly
   one copy reaches `--softcore-single-copy-threshold`, and it misses at most
   `max(1, round(0.05 x genome_count))` genomes. Up to two of its members are taken as
   representatives.
2. **Query pool.** Only proteins that are still unassigned or sit in a cluster of at most two
   members, and that belong to a missing genome of some candidate, are used as queries. The
   rescue therefore never steals members from established orthogroups.
3. **Targeted alignment.** The query set is searched against the representative set with
   `--align-method` / `--diamond-mode` and the `--threads` budget, using its own quality filters:

   ```text
   --softcore-min-identity           20.0
   --softcore-min-coverage           0.5
   --softcore-max-evalue             1e-5
   ```

4. **Unambiguous assignment.** Per query only the best cluster is kept, and per
   (cluster, missing genome) at most one protein is rescued, resolved in descending bitscore
   order, so one protein can never be added to two clusters. Source clusters that lose all their
   members are dropped.

Intermediate files and the rescue report:

```text
output/intermediates/orthogroups/softcore_rescue/softcore_queries.faa
output/intermediates/orthogroups/softcore_rescue/softcore_representatives.faa
output/Orthogroups/SoftCore_Rescued.tsv
```

`SoftCore_Rescued.tsv` is written only when at least one protein is rescued, and has the fields:

```text
cluster_id
protein_index
protein_id
genome_index
genome_id
representative_protein_index
representative_protein_id
bitscore
identity
coverage
evalue
```

The number of rescued proteins equals the number of rows in this file. It is also recorded as
`softcore_rescued_count` in `OutputStats.json` and reported in `nwnet.log`:

```text
SoftCore rescue complete: successfully rescued <N> proteins into candidate core clusters.
```

Notes:

- The step runs an extra alignment, so it adds runtime; use `--no-softcore-rescue` for the
  fastest possible run or when you want the raw MCL result.
- It is skipped silently when `protein_sequences.faa` is unavailable (for example when Stage 4
  is re-run against an intermediates directory that was already cleaned).
- Raising `--softcore-min-identity` / `--softcore-min-coverage` or lowering
  `--softcore-max-evalue` makes the rescue more conservative; lowering
  `--softcore-coverage-threshold` widens the candidate window.

## 11. Key Parameter Summary

### 11.1 Input/Output

```text
--input-dir      input FASTA directory
--output-dir     output directory
--force          force re-running completed tasks, and allow an existing final-result directory
--clean-intermediates
                 after successful completion, delete intermediates/, keeping only Orthogroups/ and nwnet.log
--keep-original-ids
                 keep original sequence IDs when globally unique (default off, IDs become <file_stem>|<id>)
--jaccard-update enable Jaccard weight update in Stage 2 (default off)
```

### 11.2 Alignment Parameters

```text
--align-method        diamond / blastp, default diamond
--diamond-mode        fast / mid-sensitive / sensitive / more-sensitive, default fast
                      (only used with --align-method diamond)
--max-target-seqs     maximum subject hits reported per query, default 500
--threads             total thread count
--rbh-parallel-jobs   genome pairs filtered concurrently in Stage 1, default half of --threads
--min-identity        default 20.0
--min-coverage        default 0.5
--max-evalue          default 1e-5
--weighting           identity / bitscore / evalue / normbitscore, default normbitscore
--unassigned-makeup / --no-unassigned-makeup
                      makeup alignment for orphan proteins after Stage 1, default enabled
```

### 11.3 Small-world Network Parameters

```text
--k              default n/4; odd values are adjusted to even where possible
--p              default 0.2
--seed           default 42; seeds both the small-world graph and Louvain community detection
```

### 11.4 Network Optimization Parameters

```text
--network-method                         RBH / cutoff / GBR / GBR_MAD, default RBH
--min-weight                             threshold for the cutoff method, default 0.2
--min-cc-size-for-representatives        default 5
--min-representatives                    default 1
--max-representatives                    default 5
--skip-largest-meta-components           default 3
--max-meta-component-protein-count       default 5000
--cross-cc-weight-discount               default 0.01 (cross-CC edge-filling weight discount; 1.0 disables the discount)
```

### 11.5 MCL and Post-MCL Parameters

```text
--mcl-mode                         global / adaptive, default adaptive
--mcl-executable                   default mcl
--inflation                        default 1.2
--min-cc-size-for-adaptive-mcl     default 10
--modularity-threshold             default 0.3
--inflation-min                    default 1.2
--inflation-max                    default 1.5
--genome-coverage-threshold        default 0.9 (core single-copy override)
--single-copy-threshold            default 0.9 (core single-copy override)
--copy-number-threshold            default 2.0
--post-mcl-refinement / --no-post-mcl-refinement
                                   default true
--post-mcl-min-connectivity        default 0.5
--post-mcl-min-genome-jaccard      default 0.8
```

### 11.6 SoftCore Rescue Parameters

```text
--softcore-rescue / --no-softcore-rescue   default enabled
--softcore-coverage-threshold              default 0.95
--softcore-single-copy-threshold           default 0.90
--softcore-min-identity                    default 20.0
--softcore-min-coverage                    default 0.5
--softcore-max-evalue                      default 1e-5
```

See 10.9 for the mechanism and output files.

### 11.7 Result Export Parameters

```text
--benchmark-export none
--benchmark-export pairwise
```

## 12. Logging and Progress

All key screen output from the program is written to:

```text
output/nwnet.log
```

Includes:

```text
input directory, output directory
thread count
alignment tool
MCL mode
preflight results
start and end of each stage
small-world network parameters and metrics
alignment job progress bar
cross-CC all-to-all progress bar
Adaptive MCL large-CC analysis progress bar
per-stage elapsed time
total elapsed time
```

## 13. Resume and force

Resumable parts:

```text
Stage 1 genome pairwise-comparison jobs
Stage 2 cross-CC all-to-all jobs
Stage 3 adaptive MCL jobs
```

Without `--force`, the program tries to reuse completed tasks, but validates the task identity and key parameters before reuse.

Stage 3 adaptive MCL jobs additionally validate:

```text
current CC node-set signature node_signature
current CC internal-edge and edge-weight signature edge_signature
MCL-related parameters parameters
whether clusters.tsv exists
whether status.json is done
```

Therefore, if the upstream network, CC partitioning, or MCL parameters change, old `adaptive_jobs/cc_<cc_id>/` directories are not mistakenly reused; the MCL for the corresponding CC is re-run instead.

If `--force` is added:

```text
force re-running resumable tasks
allow re-running in an existing final Orthogroups result directory
```

To avoid unintentional reuse or overwriting of final results, if the following is detected:

```text
files already exist in <output_dir>/Orthogroups/
```

and `--force` is absent, the program terminates and prompts the user.

## 14. Recommended Test Strategies

### 14.1 Quick Functional Test

Small datasets can use the default parameters:

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir test_result \
  --threads 8
```

### 14.2 Compare RBH and GBR

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_rbh \
  --threads 32 \
  --network-method RBH
```

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_gbr \
  --threads 32 \
  --network-method GBR
```

### 14.3 Compare global and adaptive MCL

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_global \
  --threads 32 \
  --mcl-mode global \
  --inflation 1.2
```

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_adaptive \
  --threads 32 \
  --mcl-mode adaptive
```

### 14.4 Generate benchmark pairwise File

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_benchmark \
  --threads 32 \
  --benchmark-export pairwise
```

## 15. Code Module Overview

```text
nwnet/
  cli.py                 command-line entry point
  parameters.py          pipeline-wide parameter definitions and CLI registration
  pipeline.py            overall pipeline orchestration
  stage_runner.py        Stage 2 / Stage 3 internal subprocess entry point
  preflight.py           tool preflight checks

  core/
    models.py            common data structures
    io_utils.py          common IO
    memory.py            inter-stage memory release and Linux malloc_trim
    scheduler.py         thread auto-scheduling
    progress.py          logging and progress bars
    signatures.py        node-set signatures

  alignment/
    base.py              alignment backend base class and external command execution
    factory.py           align_method-to-backend selection
    diamond.py           DIAMOND backend
    blastp.py            BLASTP backend
    hits.py              hit parsing, filtering, and weight computation

  initial_network/
    pipeline.py          Stage 1 main pipeline
    fasta.py             FASTA parsing and ID normalization
    mapping.py           integer ID mapping and sequence-index output
    small_world.py       Newman-Watts-Strogatz small-world network
    jobs.py              genome pairwise-comparison job state
    makeup.py            Stage 1 orphan-gene makeup alignment mechanism

  network_optimization/
    pipeline.py          Stage 2 main pipeline
    graph_io.py          network and mapping-table read/write
    base_filters.py      RBH / cutoff / GBR (with GBR_MAD fallback)
    graph_utils.py       CC, weighted degree, 2-hop Jaccard
    representatives.py   representative sequence selection
    sequences.py         extract sequences by protein_index
    meta_graph.py        CC meta-graph and edge-filling job generation
    jobs.py              cross-CC all-to-all job state

  mcl/
    pipeline.py          Stage 3 main pipeline
    graph_io.py          optimized network and clusters read/write
    louvain.py           igraph Louvain and modularity
    adaptive.py          copy-number-ratio-driven adaptive inflation decision
    mcl_runner.py        external MCL invocation
    jobs.py              adaptive MCL job state

  orthogroups/
    pipeline.py          Stage 4 main pipeline
    loader.py            genomes/proteins/clusters reading
    summary.py           OG sorting, classification, single-copy determination
    rescue.py            Stage 4 SoftCore targeted representative-sequence rescue mechanism
    writer.py            Orthogroups output file writing
    benchmark.py         pairwise benchmark export
```

## 16. Current Test Status

Current unit test command:

```bash
python -m unittest discover -s tests -v
```

Current test results:

```text
Ran 48 tests
OK
```
