# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""
The plinder.core.scores subpackage provides a consistent API for querying
the various parquet collections in the PLINDER dataset. The preferred
parquet reader engine is duckdb, but much of the code previously used
pandas and pyarrow directly. The internal query API supports converting
the same pyarrow query filters used in pd.read_parquet into raw SQL for
duckdb to execute.
"""

from .alignment import expand_alignment_cigar, map_chain_alignment
from .custom import (
    CustomProteinSearchConfig,
    CustomScoringResult,
    CustomSequenceScoringResult,
    resolve_custom_scoring_assets,
    score_custom_cif_files,
    score_custom_sequence_file,
)
from .interface import (
    iter_interface_similarity,
    query_half_interface_similarity,
    query_interface_similarity,
)
from .ligand import (
    cross_ligand_chemical_similarity,
    iter_ligand_similarity,
    query_ligand_chemical_similarity,
    query_ligand_similarity,
)
from .protein import query_chain_overlap, query_protein_similarity
from .query import iter_score_batches
from .reconstruct import (
    prefetch_similarity_alignments,
    reconstruct_interface_similarity_scores,
    reconstruct_similarity_scores,
)
from .search import search

__all__ = [
    "search",
    "expand_alignment_cigar",
    "map_chain_alignment",
    "query_ligand_similarity",
    "iter_ligand_similarity",
    "iter_score_batches",
    "query_ligand_chemical_similarity",
    "cross_ligand_chemical_similarity",
    "query_interface_similarity",
    "iter_interface_similarity",
    "query_half_interface_similarity",
    "query_chain_overlap",
    "query_protein_similarity",
    "CustomProteinSearchConfig",
    "CustomScoringResult",
    "CustomSequenceScoringResult",
    "resolve_custom_scoring_assets",
    "score_custom_cif_files",
    "score_custom_sequence_file",
    "prefetch_similarity_alignments",
    "reconstruct_interface_similarity_scores",
    "reconstruct_similarity_scores",
]
