# NWNet

**Small-world network based orthogroup inference.**

NWNet infers orthogroups from protein FASTA files (one file per genome) through a four-stage pipeline. To avoid the quadratic cost of all-against-all sequence comparison, NWNet builds a Newman–Watts–Strogatz small-world graph over the input genomes and aligns proteins only along the edges of this graph; a graph-based network-optimization step then recovers orthologs that the sparse initial alignment would otherwise miss.

## Key features

- **Small-world sparsification** — at the default neighbourhood size (k = n/4), NWNet removes roughly 70% of the genome-pair comparisons while keeping the genome graph connected and every genome sampled at least k times.
- **Four network filters** — reciprocal best hit (RBH), a fixed cutoff, and graph-based refinement with a median/MAD fallback (GBR, GBR_MAD).
- **Adaptive Markov clustering** — global MCL or adaptive MCL with an inflation interpolated from subgraph density.
- **Main-tier accuracy** — on the Quest for Orthologs 2022 benchmark, NWNet reaches precision comparable to scalability-oriented methods such as FastOMA.

## Installation

NWNet requires Python ≥ 3.10.

```bash
git clone https://github.com/MSE-Lab/NWNet.git
cd NWNet
pip install -e .
```

`pip install -e .` installs the Python dependencies automatically.

## Dependencies

### Python libraries (installed automatically by pip)

| Library | Minimum version | Purpose |
| :--- | :--- | :--- |
| `igraph` | 0.11 | Graph construction, connected components, and network representation |
| `numpy` | 1.24 | Numerical computation |
| `matplotlib` | 3.7 | Plotting |

### External tools (install separately; must be on `PATH`)

| Tool | Required for | Purpose |
| :--- | :--- | :--- |
| [DIAMOND](https://github.com/bbuchfink/diamond) | `nwnet run` | Protein alignment (default backend) |
| [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/) (`blastp`) | `nwnet run` | Optional alternative backend (`--align-method blastp`) |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | `nwnet run` | Optional alternative backend (`--align-method mmseqs2`) |
| [MCL](https://micans.org/mcl/) | `nwnet run` | Graph clustering |
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | `nwnet phylo` | Single-gene alignment |
| [trimAl](https://github.com/inab/trimal) | `nwnet phylo` | Alignment trimming |
| [FastTree](http://www.microbesonline.org/fasttree/) | `nwnet phylo` | Tree inference |

## Quick start

```bash
nwnet run \
  --input-dir /path/to/protein_fastas \
  --output-dir /path/to/result \
  --threads 32
```

The input is a directory of protein FASTA files, one per genome. The orthogroups are written to `result/Orthogroups/Orthogroups.txt`.

## Usage

NWNet provides four subcommands:

- **`nwnet run`** — the full orthology pipeline (small-world network → alignment → network optimization → clustering → orthogroup output).
- **`nwnet compare`** — evaluate the agreement between two orthogroup sets (adjusted Rand index, adjusted/normalized mutual information, Fowlkes–Mallows index, V-measure, and split/merge statistics).
- **`nwnet pan`** — pangenome analysis: classify orthogroups into core/softcore/shell/cloud, fit the pangenome accumulation curve (Heaps' law), and produce visualisations.
- **`nwnet phylo`** — build a supermatrix species tree from single-copy core orthogroups (MAFFT + trimAl + FastTree).

Key options for `nwnet run`:

```
--network-method {RBH,cutoff,GBR,GBR_MAD}   base network filter (default: RBH)
--weighting      {identity,bitscore,evalue,normalized_bitscore}
                                            edge weighting (default: normalized_bitscore)
--k              n                          neighbourhood size (default: n/4)
--p              p                          rewiring probability (default: 0.2)
--mcl-mode       {global,adaptive}          clustering mode (default: adaptive)
--inflation      i                          MCL inflation (default: 1.2)
```

Run `nwnet run --help` for the complete list of options.

## Documentation

- [`nwnet run` user guide](docs/nwnet-run-user-guide.md) — the orthology inference pipeline
- [`nwnet compare` user guide](docs/nwnet-compare-user-guide.md) — compare two orthogroup sets
- [`nwnet pan` user guide](docs/nwnet-pan-user-guide.md) — pangenome analysis
- [`nwnet phylo` user guide](docs/nwnet-phylo-user-guide.md) — species-tree reconstruction

## Citation

*[To be added upon publication.]*

## License

NWNet is licensed under the GNU General Public License v3 (GPL-3.0-or-later). See [LICENSE](LICENSE).
