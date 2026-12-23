# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""Paths and table keys for a published PLINDER release."""

from __future__ import annotations

import json
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from re import fullmatch
from typing import Any

from plinder.core.utils import cpl
from plinder.core.utils.config import get_config


def prune_pna_contact_shards(directory: Path, expected: Iterable[Path]) -> None:
    """Remove only obsolete, regular files in the PNA shard namespace."""
    names = {path.name for path in expected}
    for path in directory.glob("*.parquet"):
        if (
            path.name not in names
            and fullmatch(r"([0-9a-z]{2}|empty)\.parquet", path.name)
            and not path.is_symlink()
            and path.is_file()
        ):
            path.unlink(missing_ok=True)


def _require_file(path: Path, *, description: str) -> Path:
    if path.is_file():
        return path
    mode = "offline cache" if cpl.is_offline() else "release cache"
    raise FileNotFoundError(f"missing {description} in {mode}: {path}")


def _release_file(
    name: str,
    *,
    data_dir: Path | None,
    description: str,
    **parameters: str,
) -> Path:
    """Resolve a scoring file, preserving context in missing-file errors."""
    release = PlinderRelease(data_dir)
    if data_dir is not None:
        return _require_file(release.path(name, **parameters), description=description)
    try:
        return release.fetch(name, **parameters)
    except FileNotFoundError as exc:
        mode = "offline cache" if cpl.is_offline() else "release cache"
        raise FileNotFoundError(
            f"missing {description} in {mode}: {release.path(name, **parameters)}"
        ) from exc


RELEASE_PATHS = {
    "score_store": "score_store",
    "score_store_manifest": "score_store/{artifact}/manifest.json",
    "annotation_table": "index/annotation_table.parquet",
    "system_validation": "index/system_validation.parquet",
    "entry_chains": "index/entry_chains.parquet",
    "entry_biounit_chains": "index/entry_biounit_chains.parquet",
    "entry_metadata": "index/entry_metadata.parquet",
    "entry_sources": "index/entry_sources.parquet",
    "linked_apo_structures": "index/linked_apo_structures.parquet",
    "interface_apo_structures": "index/interface_apo_structures.parquet",
    "interface_annotations": "index/interface_annotation_table.parquet",
    "alignment_chain_lookup": "index/alignment_chain_lookup.parquet",
    "ligand_pocket_membership": "index/ligand_pocket_membership.parquet",
    "ligand_pocket_residues": "index/ligand_pocket_residues.parquet",
    "protein_nucleic_acid_contacts": "index/protein_nucleic_acid_contacts",
    "protein_nucleic_acid_contact_shard": (
        "index/protein_nucleic_acid_contacts/{shard}.parquet"
    ),
    "protein_nucleic_acid_contact_manifest": (
        "index/protein_nucleic_acid_contact_shards.parquet"
    ),
    "ligand_pocket_representatives": ("index/ligand_pocket_representatives.parquet"),
    "ligand_clusters": "index/ligand_clusters.parquet",
    "ligand_affinity": "index/ligand_affinity.parquet",
    "bindingdb_measurements": "index/bindingdb_measurements.parquet",
    "ligand_mmp_pairs": "index/ligand_mmp_pairs.parquet",
    "interface_half_representatives": ("index/interface_half_representatives.parquet"),
    "interface_membership": "index/interface_membership.parquet",
    "interface_representatives": "index/interface_representatives.parquet",
    "interface_clusters": "index/interface_clusters.parquet",
    "protein_sequence_clusters": "protein_clusters/sequence.parquet",
    "protein_structure_clusters": "protein_clusters/structure.parquet",
    "alignment_cigars": "alignment_cigars",
    "alignment_cigar_shard": (
        "alignment_cigars/search_db={search_db}/alignment_type={alignment_type}/"
        "shard={shard}.parquet"
    ),
    "ligand_archives": "ligand_archives",
    "ligand_archive": "ligand_archives/{shard}.parquet",
    "ligand_scores": "ligand_scores",
    "ligand_sampling": "ligand_sampling",
    "interface_sampling": "interface_sampling",
    "search_databases": "search_databases",
    "search_database": "search_databases/holo_{backend}",
    "search_database_overlay": "search_databases/weekly_delta/holo_{backend}",
    "monomer_search_database": "search_databases/monomer_{backend}",
    "monomer_search_database_overlay": (
        "search_databases/weekly_delta/monomer_{backend}"
    ),
    "search_database_shadowed_entries": "search_databases/shadowed_entries.parquet",
    "protein_similarity_scores": "exports/protein_similarity_scores",
    "protein_similarity_score_shard": (
        "exports/protein_similarity_scores/alignment_type={alignment_type}/"
        "shard={shard}.parquet"
    ),
    "monomer_similarity_scores": "exports/monomer_similarity_scores",
    "ligand_similarity_scores": "exports/ligand_similarity_scores.parquet",
    "interface_similarity_scores": "exports/interface_similarity_scores.parquet",
    "interface_half_similarity_scores": (
        "exports/interface_half_similarity_scores.parquet"
    ),
}


RELEASE_TABLES: dict[str, dict[str, Any]] = {
    "annotation": {
        "artifact": "annotation_table",
        "row_description": "ligand",
        "primary_key": ("ligand_id",),
    },
    "system_validation": {
        "artifact": "system_validation",
        "row_description": "ligand-binding system validation summary",
        "primary_key": ("system_id",),
    },
    "entry_chains": {
        "artifact": "entry_chains",
        "row_description": "polymer chain in a PDB entry",
        "primary_key": ("entry_pdb_id", "chain_asym_id"),
    },
    "entry_biounit_chains": {
        "artifact": "entry_biounit_chains",
        "row_description": "chain instance in a biological assembly",
        "primary_key": ("entry_pdb_id", "biounit_id", "chain_instance"),
    },
    "entry_metadata": {
        "artifact": "entry_metadata",
        "row_description": "PDB entry",
        "primary_key": ("entry_pdb_id",),
    },
    "entry_sources": {
        "artifact": "entry_sources",
        "row_description": "PDB entry",
        "primary_key": ("entry_pdb_id",),
    },
    "linked_apo_structures": {
        "artifact": "linked_apo_structures",
        "row_description": "ranked apo chain linked to a holo ligand",
        "primary_key": ("reference_system_id", "rank"),
    },
    "interface_apo_structures": {
        "artifact": "interface_apo_structures",
        "row_description": "ranked apo chain linked to one protein-interface side",
        "primary_key": ("reference_system_id", "reference_side", "rank"),
    },
    "interface_annotations": {
        "artifact": "interface_annotations",
        "row_description": "protein-chain interface in a biological assembly",
        "primary_key": ("system_id",),
    },
    "alignment_chain_lookup": {
        "artifact": "alignment_chain_lookup",
        "row_description": "protein chain in the release search databases",
        "primary_key": ("entry_pdb_id", "chain_asym_id"),
    },
    "ligand_pocket_membership": {
        "artifact": "ligand_pocket_membership",
        "row_description": "ligand directed-set-cover assignment",
        "primary_key": ("ligand_id",),
    },
    "ligand_pocket_residues": {
        "artifact": "ligand_pocket_residues",
        "row_description": "receptor residue neighboring a proper ligand",
        "primary_key": (
            "ligand_id",
            "chain_instance",
            "residue_label_seq_id",
        ),
    },
    "protein_nucleic_acid_contacts": {
        "artifact": "protein_nucleic_acid_contacts",
        "optional": True,
        "row_description": "protein-residue/nucleotide contact in a biological assembly",
        "primary_key": (
            "pna_id",
            "protein_chain",
            "protein_label_seq_id",
            "nucleic_acid_label_seq_id",
        ),
    },
    "ligand_pocket_representatives": {
        "artifact": "ligand_pocket_representatives",
        "row_description": "ligand-pocket representative",
        "primary_key": ("representative_ligand_id",),
    },
    "ligand_clusters": {
        "artifact": "ligand_clusters",
        "row_description": "ligand cluster assignments",
        "primary_key": ("ligand_id",),
    },
    "ligand_affinity": {
        "artifact": "ligand_affinity",
        "row_description": "ligand with sequence-checked BindingDB affinity",
        "primary_key": ("ligand_id",),
    },
    "bindingdb_measurements": {
        "artifact": "bindingdb_measurements",
        "row_description": "BindingDB Ki or Kd measurement with a PDB ligand cross-reference",
        "primary_key": ("source_row", "pdb_id", "ligand_het_id", "endpoint"),
    },
    "ligand_mmp_pairs": {
        "artifact": "ligand_mmp_pairs",
        "row_description": "matched molecular pair and shared core",
        "primary_key": (
            "ligand_smiles_id_1",
            "ligand_smiles_id_2",
            "transformation",
            "shared_core_smiles",
        ),
    },
    "interface_half_representatives": {
        "artifact": "interface_half_representatives",
        "row_description": "representative half-interface",
        "primary_key": ("half_interface_id",),
    },
    "interface_membership": {
        "artifact": "interface_membership",
        "row_description": "protein-interface representative assignment",
        "primary_key": ("system_id",),
    },
    "interface_representatives": {
        "artifact": "interface_representatives",
        "row_description": "protein-interface representative",
        "primary_key": ("representative_system_id",),
    },
    "interface_clusters": {
        "artifact": "interface_clusters",
        "row_description": "protein-interface cluster assignments",
        "primary_key": ("system_id",),
    },
    "protein_sequence_clusters": {
        "artifact": "protein_sequence_clusters",
        "row_description": "protein-chain sequence cluster assignment from MMseqs",
        "primary_key": ("entry_pdb_id", "chain_asym_id"),
    },
    "protein_structure_clusters": {
        "artifact": "protein_structure_clusters",
        "row_description": "protein-chain structure cluster assignment from Foldseek",
        "primary_key": ("entry_pdb_id", "chain_asym_id"),
    },
}


@dataclass(frozen=True)
class PlinderRelease:
    """Resolve named paths within a local or configured PLINDER release."""

    data_dir: Path | None = None

    def _relative_path(self, name: str, **parameters: str) -> Path:
        try:
            template = RELEASE_PATHS[name]
        except KeyError as exc:
            choices = ", ".join(sorted(RELEASE_PATHS))
            raise KeyError(
                f"unknown release artifact {name!r}; choose from: {choices}"
            ) from exc

        for parameter, value in parameters.items():
            value = str(value)
            if not value or value in {".", ".."} or Path(value).name != value:
                raise ValueError(
                    f"artifact parameter {parameter!r} must be one path component"
                )
        try:
            return Path(template.format(**parameters))
        except KeyError as exc:
            raise ValueError(f"missing artifact parameter {exc.args[0]!r}") from exc

    def path(self, name: str, **parameters: str) -> Path:
        """Return the expected local path without fetching it."""
        root = self.data_dir or Path(get_config().data.plinder_dir)
        return Path(root) / self._relative_path(name, **parameters)

    def fetch(self, name: str, **parameters: str) -> Path:
        """Fetch a configured artifact or check an explicit local release."""
        relative = self._relative_path(name, **parameters)
        path = (
            Path(self.data_dir) / relative
            if self.data_dir is not None
            else cpl.get_plinder_path(rel=relative.as_posix())
        )
        if not path.exists():
            raise FileNotFoundError(
                f"PLINDER release artifact {name!r} is unavailable at {path}"
            )
        return path

    def _pna_contact_manifest(
        self, *, optional: bool = False
    ) -> dict[str, dict[str, Any]]:
        """Read the authoritative shard list and footer expectations."""
        import pyarrow.parquet as pq

        try:
            manifest = self.fetch("protein_nucleic_acid_contact_manifest")
        except FileNotFoundError:
            if optional:
                return {}
            raise
        rows = pq.read_table(
            manifest,
            columns=[
                "shard",
                "input_sha256",
                "num_contacts",
                "contact_cutoff_angstrom",
                "source_minor_revision_overrides",
            ],
        ).to_pylist()
        shards = [row["shard"] for row in rows]
        if (
            not shards
            or any(
                not isinstance(shard, str)
                or fullmatch(r"[0-9a-z]{2}|empty", shard) is None
                for shard in shards
            )
            or len(set(shards)) != len(shards)
            or ("empty" in shards and len(shards) != 1)
        ):
            raise ValueError(f"Invalid PNA contact shard list in {manifest}")
        return {row["shard"]: row for row in rows}

    def fetch_pna_contact_shards(
        self,
        *,
        optional: bool = False,
        force_progress: bool = False,
        shards: Iterable[str] | None = None,
    ) -> list[Path]:
        """Resolve and verify all published PNA shards, or a requested subset."""
        manifest = self._pna_contact_manifest(optional=optional)
        selected = set(manifest) if shards is None else manifest.keys() & set(shards)
        paths_by_shard = {
            shard: self.path("protein_nucleic_acid_contact_shard", shard=shard)
            for shard in sorted(selected)
        }
        paths = list(paths_by_shard.values())
        if self.data_dir is None and paths:
            cpl.download_paths(paths=paths, force_progress=force_progress)
        missing = [path.name for path in paths if not path.is_file()]
        if missing:
            raise FileNotFoundError(
                f"Incomplete PNA contact export: {len(missing)} listed shards "
                f"are missing ({', '.join(missing[:5])})"
            )
        if paths:
            import pyarrow.parquet as pq

            for shard, path in paths_by_shard.items():
                row = manifest[shard]
                footer = pq.read_metadata(path)
                metadata = footer.metadata or {}
                expected_overrides = {
                    item["entry_pdb_id"]: [item["major"], item["actual_minor"]]
                    for item in row["source_minor_revision_overrides"]
                }
                if (
                    metadata.get(b"input_sha256") != row["input_sha256"].encode()
                    or footer.num_rows != row["num_contacts"]
                    or metadata.get(b"contact_cutoff_angstrom")
                    != str(row["contact_cutoff_angstrom"]).encode()
                    or json.loads(metadata.get(b"source_revision_overrides", b"{}"))
                    != expected_overrides
                ):
                    raise ValueError(
                        f"Stale PNA contact shard {path}: footer does not match "
                        "the release manifest"
                    )
        return paths

    def table(self, name: str) -> dict[str, Any]:
        """Return the path name, row description, and key for a release table."""
        try:
            return RELEASE_TABLES[name]
        except KeyError as exc:
            choices = ", ".join(sorted(RELEASE_TABLES))
            raise KeyError(
                f"unknown release table {name!r}; choose from: {choices}"
            ) from exc
