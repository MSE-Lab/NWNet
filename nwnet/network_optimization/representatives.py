from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from nwnet.core.io_utils import write_tsv

from .graph_io import ProteinInfo, WeightedEdge
from .graph_utils import weighted_degree
from .sequences import extract_sequences, write_indexed_fasta


@dataclass(frozen=True, slots=True)
class ConnectedComponentInfo:
    cc_id: int
    nodes: set[int]
    edge_count: int


@dataclass(frozen=True, slots=True)
class RepresentativeRecord:
    cc_id: int
    protein_index: int
    weighted_degree: float
    layer: int


def component_infos(components: list[set[int]], edges: list[WeightedEdge]) -> list[ConnectedComponentInfo]:
    component_by_node: dict[int, int] = {}
    for cc_id, component in enumerate(components):
        for node in component:
            component_by_node[node] = cc_id
    edge_counts = [0] * len(components)
    for edge in edges:
        source_cc = component_by_node.get(edge.source)
        if source_cc is not None and source_cc == component_by_node.get(edge.target):
            edge_counts[source_cc] += 1
    return [
        ConnectedComponentInfo(cc_id=cc_id, nodes=component, edge_count=edge_counts[cc_id])
        for cc_id, component in enumerate(components)
    ]


def select_representatives(
    components: list[ConnectedComponentInfo],
    edges: list[WeightedEdge],
    min_cc_size: int,
    min_representatives: int,
    max_representatives: int,
) -> list[RepresentativeRecord]:
    degree = weighted_degree(edges)
    representatives: list[RepresentativeRecord] = []
    for component in components:
        size = len(component.nodes)
        if size < min_cc_size:
            continue
        count = min(max_representatives, max(min_representatives, math.ceil(math.sqrt(size))), size)
        ordered = sorted(component.nodes, key=lambda node: (-degree.get(node, 0.0), node))
        layers = _split_layers(ordered, count)
        selected: set[int] = set()
        for layer_index, layer_nodes in enumerate(layers):
            if not layer_nodes:
                continue
            selected_node = layer_nodes[0]
            selected.add(selected_node)
            representatives.append(
                RepresentativeRecord(component.cc_id, selected_node, degree.get(selected_node, 0.0), layer_index)
            )
        if len(selected) < count:
            for node in ordered:
                if node in selected:
                    continue
                selected.add(node)
                representatives.append(
                    RepresentativeRecord(component.cc_id, node, degree.get(node, 0.0), len(selected) - 1)
                )
                if len(selected) == count:
                    break
    return representatives


def write_connected_components(path: Path, components: list[ConnectedComponentInfo]) -> None:
    write_tsv(
        path,
        ["cc_id", "protein_count", "edge_count"],
        ([component.cc_id, len(component.nodes), component.edge_count] for component in components),
    )


def write_representatives(path: Path, representatives: list[RepresentativeRecord], proteins: dict[int, ProteinInfo]) -> None:
    write_tsv(
        path,
        ["cc_id", "protein_index", "protein_id", "genome_index", "weighted_degree", "layer"],
        (
            [
                representative.cc_id,
                representative.protein_index,
                proteins[representative.protein_index].protein_id,
                proteins[representative.protein_index].genome_index,
                f"{representative.weighted_degree:.6g}",
                representative.layer,
            ]
            for representative in representatives
        ),
    )


def write_representative_fasta(
    path: Path,
    sequence_fasta: Path,
    representatives: list[RepresentativeRecord],
    proteins: dict[int, ProteinInfo],
) -> None:
    indices = [representative.protein_index for representative in representatives]
    sequences = extract_sequences(sequence_fasta, set(indices))
    write_indexed_fasta(path, indices, proteins, sequences)


def _split_layers(nodes: list[int], layer_count: int) -> list[list[int]]:
    if layer_count <= 0:
        return []
    chunk_size = math.ceil(len(nodes) / layer_count)
    return [nodes[start : start + chunk_size] for start in range(0, len(nodes), chunk_size)][:layer_count]
