# Changelog

All notable changes to NWNet are documented in this file. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and NWNet adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-11-29

Initial public release.

### Added

- `nwnet run` — the four-stage orthology pipeline: Newman–Watts small-world
  sparsification of the genome graph, DIAMOND or BLAST+ alignment along its edges,
  graph-based network optimisation across connected components, and global or adaptive
  Markov clustering, followed by orthogroup output with SoftCore representative rescue.
- `nwnet compare` — agreement between two orthogroup sets (adjusted Rand index, adjusted
  and normalised mutual information, Fowlkes–Mallows index, V-measure, split/merge events).
- `nwnet pan` — pangenome analysis: core/softcore/shell/cloud classification, Heaps' law
  fit of the accumulation curve, and the associated plots.
- `nwnet phylo` — supermatrix species tree from single-copy core orthogroups
  (MAFFT + trimAl + FastTree).
- Four network filters (`RBH`, `cutoff`, `GBR`, `GBR_MAD`) and four edge weightings
  (`identity`, `bitscore`, `evalue`, `normbitscore`).
- Resumable execution: every alignment, component and clustering job records a signature
  of the parameters it was run with, so a rerun reuses only the work that is still valid,
  and `--force` rebuilds everything.
- `--keep-original-ids`: keep original sequence IDs when they are globally unique
  (instead of prefixing the genome filename).
- User guides for all four subcommands under `docs/`.

### Changed

- `--diamond-mode` now defaults to `fast` (previously `more-sensitive`).
- Jaccard weight update is now disabled by default; re-enable it with `--jaccard-update`.
- Vectorised the network filters (RBH, cutoff, GBR, GBR_MAD), edge deduplication and hit
  parsing with NumPy, parallelised connected-component database builds and the Jaccard
  weight update, and moved Louvain decisions into a fork process pool — substantially
  faster without changing the output.

[Unreleased]: https://github.com/MSE-Lab/NWNet/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/MSE-Lab/NWNet/releases/tag/v0.1.0
