# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
from __future__ import annotations

import re
from functools import cache
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq

from plinder.core.release import RELEASE_TABLES, PlinderRelease
from plinder.core.scores.metrics import (
    CHEMICAL_CLUSTER_SUMMARY_COLUMNS,
    is_chemical_cluster_metric,
)
from plinder.data import column_descriptions

TSV_DIR = Path(column_descriptions.__file__).parent
TABLE_TSV_DIR = TSV_DIR / "tables"

_PUBLISHED_INTERFACE_COVER_COLUMN = re.compile(
    r"(?:interface_qcov__\d+__(?:directed_set_cover|reciprocal_component)|"
    r"interface_side_qcov__\d+__chain_[12]_(?:directed_set_cover|reciprocal_component))"
)
_PUBLISHED_LIGAND_COMPONENT_COLUMN = re.compile(
    r"[^_]+(?:_[^_]+)*__\d+__ligand__reciprocal_component"
)

DERIVED_COLUMN_DESCRIPTIONS = {
    "pna_id": "PNA identifier keyed by entry, assembly, and nucleic-acid chain instance",
    "protein_chain": "Protein assembly-chain instance ID",
    "protein_label_seq_id": "Protein residue label_seq_id in the source mmCIF",
    "protein_res_name": "Chemical component ID of the protein residue",
    "nucleic_acid_chain": "Nucleic-acid assembly-chain instance ID",
    "nucleic_acid_label_seq_id": "Nucleotide label_seq_id in the source mmCIF",
    "nucleic_acid_res_name": "Chemical component ID of the nucleotide",
    "min_distance": "Minimum protein–nucleotide heavy-atom distance in Å",
    "base_distance": "Minimum distance to a nucleobase atom in Å, null if outside cutoff",
    "backbone_distance": "Minimum distance to a sugar/phosphate atom in Å, null if outside cutoff",
    "other_distance": "Minimum distance to an unclassified nucleotide atom in Å, null if outside cutoff",
    "ligand_binding_affinity": (
        "Median pKi or pKd for uncensored BindingDB measurements with one endpoint "
        "and a target sequence matching this ligand's receptor; missing if ambiguous"
    ),
    "ligand_binding_affinity_endpoint": (
        "BindingDB endpoint (Ki or Kd) used for ligand_binding_affinity"
    ),
    "ligand_binding_affinity_measurement_count": (
        "Number of BindingDB measurements used for ligand_binding_affinity"
    ),
    "system_has_binding_affinity": (
        "Whether any ligand in the system has an unambiguous, sequence-matched "
        "BindingDB affinity"
    ),
    "pdbid_ligid": "PDB ID and ligand HET code reported in a BindingDB cross-reference",
    "pdb_id": "PDB ID reported in a BindingDB ligand-target-complex cross-reference",
    "ligand_het_id": "Ligand HET code reported by BindingDB",
    "reactant_set_id": "BindingDB source reactant-set identifier, when provided",
    "monomer_id": "BindingDB source monomer identifier, when provided",
    "curation_source": "BindingDB curation or imported-data source",
    "article_doi": "DOI of the source publication, when provided by BindingDB",
    "bindingdb_entry_doi": "BindingDB DOI for the source entry, when provided",
    "source_row": "Zero-based row number in the source BindingDB TSV",
    "target_sequences": "All target-chain sequences reported for this measurement",
    "target_sequence": (
        "Target-chain sequence when exactly one was reported; otherwise missing"
    ),
    "endpoint": "Measured affinity endpoint: Ki or Kd",
    "raw_value": "BindingDB affinity value in nM, including any inequality sign",
    "relation": (
        "Equality or inequality for the pKi/pKd value; reversed from the nM "
        "inequality because the logarithmic scale is inverse"
    ),
    "value_nm": "Numeric affinity value in nM without its inequality sign",
    "pchembl": "pKi or pKd (9 - log10 of nM value), before censoring checks",
    "representative_entry_pdb_id": (
        "PDB entry containing the protein-cluster representative; together with "
        "representative_chain_asym_id identifies the cluster"
    ),
    "representative_chain_asym_id": (
        "Source label_asym_id of the protein-cluster representative; missing "
        "when the chain could not be clustered"
    ),
    "is_representative": (
        "Whether this protein chain is its cluster representative; missing "
        "when the chain could not be clustered"
    ),
    "status": (
        "Protein clustering outcome: clustered, weekly_assigned (searched "
        "against fixed representatives), missing_sequence (MMseqs), or "
        "not_in_foldseek_db (Foldseek did not extract this chain from the "
        "deposited structure)"
    ),
    "chain_is_ligand_like": (
        "Whether this chain is ligand-like rather than an eligible receptor chain"
    ),
    "chain_type": "Raw CIF receptor polymer type",
    "chain_receptor_type": ("Receptor polymer category: protein, dna, rna, or dna+rna"),
    "chain_is_holo": (
        "Whether the chain participates in a holo receptor or is excluded from "
        "the apo partition"
    ),
    "chain_uniprot_ids": "UniProt accessions mapped to the chain",
    "chain_sequence": (
        "Full polymer sequence in one-letter code, keyed by the source "
        "asymmetric-chain ID"
    ),
    "chain_unresolved_fraction": (
        "Fraction of SEQRES residues without coordinates: "
        "chain_num_unresolved_residues / chain_length (0 to 1)"
    ),
    "chain_sequence_noncanonical": (
        "Full polymer sequence from _entity_poly.pdbx_seq_one_letter_code, with "
        "modified residues as (CCD) tokens"
    ),
    "chain_modified_residues": (
        "Non-canonical SEQRES monomers as {auth_seq}:{comp_id}:{asym}:{label_seq}"
        ">{parent} (details), the residue address of ligand_covalent_linkages "
        "(comp_id is entity_poly_seq.mon_id); unresolved positions have auth_seq ?; "
        "parent and details from _pdbx_struct_mod_residue, else the CCD parent"
    ),
    "biounit_id": "Biological assembly identifier",
    "chain_instance": (
        "Assembly chain instance encoded as <operation>.<label_asym_id>"
    ),
    "chain_role": "Assembly role: receptor, ligand, or water",
    "chain_num_contacting_ions": (
        "Number of ion chains contacting this assembly-chain instance"
    ),
    "chain_num_contacting_artifacts": (
        "Number of crystallization-artifact chains contacting this "
        "assembly-chain instance"
    ),
    "chain_num_contacting_other_ligands": (
        "Number of other ligand chains contacting this assembly-chain instance"
    ),
    "chain_num_contacting_proteins": (
        "Number of other polypeptide chains contacting this assembly-chain instance"
    ),
    "source_mmcif_major_revision": (
        "Major revision number of the source PDB mmCIF used during ingest"
    ),
    "source_mmcif_minor_revision": (
        "Minor revision number of the source PDB mmCIF used during ingest"
    ),
    "reference_system_id": "PLINDER system or interface linked to this apo chain",
    "reference_side": "Interface side linked to this apo chain: 1 or 2",
    "reference_chain_instance": (
        "Assembly-chain instance on the corresponding reference interface side"
    ),
    "reference_chain_asym_id": (
        "Source asymmetric-chain ID on the corresponding reference interface side"
    ),
    "linked_structure_id": "Stable identifier for the linked apo chain",
    "source_entry_id": "PDB entry containing the linked apo chain",
    "source_chain_asym_id": "Source asymmetric-chain ID of the linked apo chain",
    "source_chain_auth_id": "Author chain ID of the linked apo chain",
    "source_biounit_id": "Source biological assembly containing the apo chain",
    "source_chain_instance": "Exact biological-assembly chain instance that was scored",
    "source_num_contacting_ions": "Number of ion chains contacting the apo chain",
    "source_num_contacting_artifacts": (
        "Number of crystallization-artifact chains contacting the apo chain"
    ),
    "source_num_contacting_other_ligands": (
        "Number of other ligand chains contacting the apo chain"
    ),
    "source_num_contacting_proteins": (
        "Number of other protein chains contacting the apo chain"
    ),
    "source_resolution": "Experimental resolution of the apo source entry",
    "rank": "Apo candidate rank within the reference ligand system or interface side",
    "num_ligand_pockets": "Number of holo ligand pockets matched by this apo chain",
    "min_pocket_fident": "Minimum pocket sequence identity across matched ligands",
    "mean_pocket_fident": "Mean pocket sequence identity across matched ligands",
    "min_protein_fident_weighted_sum": (
        "Minimum chain-length-weighted protein sequence identity across matched ligands"
    ),
    "min_protein_fident_qcov_weighted_sum": (
        "Minimum chain-length-weighted protein identity times query coverage "
        "across matched ligands"
    ),
    "min_protein_lddt_weighted_sum": (
        "Minimum chain-length-weighted protein LDDT across matched ligands"
    ),
    "mmseqs_fident": "MMseqs sequence identity between reference and apo chains",
    "mmseqs_query_coverage": (
        "Fraction of the reference chain covered by the MMseqs alignment"
    ),
    "mmseqs_target_coverage": (
        "Fraction of the apo chain covered by the MMseqs alignment"
    ),
    "foldseek_lddt": (
        "Foldseek local-distance difference test score for the same chain pair"
    ),
    "selected_residue_numbers": (
        "Source-mmCIF residue numbers selected by any ligand pocket or protein "
        "interface, ordered by selected_residue_indices"
    ),
    "selected_residue_indices": (
        "Zero-based resolved-chain indices corresponding positionally to "
        "selected_residue_numbers"
    ),
    "interface_chain_1": "First canonical assembly-chain instance",
    "interface_chain_2": "Second canonical assembly-chain instance",
    "interface_chain_1_residue_numbers": (
        "Source-mmCIF residue numbers at the interface on chain 1"
    ),
    "interface_chain_1_residue_indices": (
        "Zero-based resolved-chain indices corresponding positionally to chain "
        "1 residue numbers"
    ),
    "interface_chain_2_residue_numbers": (
        "Source-mmCIF residue numbers at the interface on chain 2"
    ),
    "interface_chain_2_residue_indices": (
        "Zero-based resolved-chain indices corresponding positionally to chain "
        "2 residue numbers"
    ),
    "interface_num_contact_residue_pairs": (
        "Number of residue pairs in contact across the protein interface"
    ),
    "interface_contact_area": (
        "Voronota-LT contact area in square angstroms between the two chains in "
        "the full biological assembly; null when the assembly tessellation was "
        "skipped or failed"
    ),
    "prodigy_is_annotated": (
        "Whether PRODIGY-cryst features and a biological/crystal label are available"
    ),
    "prodigy_label": "PRODIGY-cryst BIO or XTAL interface label",
    "prodigy_probability_bio": (
        "PRODIGY-cryst probability that the interface is biological"
    ),
    "prodigy_link_density": "PRODIGY-cryst interface link-density feature",
    "prodigy_intermolecular_contacts": (
        "PRODIGY-cryst count of intermolecular atomic contacts"
    ),
    "prodigy_charged_charged_contacts": (
        "PRODIGY-cryst count of charged-charged contacts"
    ),
    "prodigy_charged_polar_contacts": ("PRODIGY-cryst count of charged-polar contacts"),
    "prodigy_charged_apolar_contacts": (
        "PRODIGY-cryst count of charged-apolar contacts"
    ),
    "prodigy_polar_polar_contacts": ("PRODIGY-cryst count of polar-polar contacts"),
    "prodigy_apolar_polar_contacts": ("PRODIGY-cryst count of apolar-polar contacts"),
    "prodigy_apolar_apolar_contacts": ("PRODIGY-cryst count of apolar-apolar contacts"),
    "representative_ligand_id": (
        "Ligand ID selected as the representative for a ligand-pocket group"
    ),
    "representative_system_id": (
        "System ID selected as the representative for a ligand pocket or "
        "protein interface"
    ),
    "receptor_chain_asym_ids": (
        "Asymmetric-chain IDs in the representative receptor-chain set"
    ),
    "receptor_set_id": (
        "Stable identifier for the representative set of receptor chains"
    ),
    "pocket_residues": (
        "Representative pocket residues encoded as asym ID, residue number, "
        "and zero-based resolved-chain index"
    ),
    "interactions": (
        "Representative protein-ligand interactions encoded with their receptor "
        "residue mapping and interaction type"
    ),
    "residue_label_seq_id": ("Receptor residue number from _atom_site.label_seq_id"),
    "residue_index": "Zero-based position among resolved residues in the chain",
    "residue_auth_seq_id": (
        "Depositor-provided receptor residue number from _atom_site.auth_seq_id"
    ),
    "residue_insertion_code": (
        "Depositor-provided receptor residue insertion code, or . when absent"
    ),
    "is_pli": (
        "Whether this pocket residue participates in a detected protein-ligand "
        "interaction"
    ),
    "half_interface_id": "Stable identifier for one representative interface side",
    "instance_chain_id": "Assembly-chain instance forming this half-interface",
    "residue_numbers": "Source-mmCIF residue numbers in this half-interface",
    "residue_indices": (
        "Zero-based resolved-chain indices corresponding positionally to "
        "residue_numbers"
    ),
    "half_interface_1_id": "First half-interface of this representative",
    "half_interface_2_id": "Second half-interface of this representative",
    "side_1_half_interface_id": (
        "Representative half-interface assigned to the first query side"
    ),
    "side_2_half_interface_id": (
        "Representative half-interface assigned to the second query side"
    ),
    "biounit_num_ligands": "Number of ligands in the biological assembly",
    "biounit_num_unique_ccd_codes": (
        "Number of distinct ligand CCD codes in the biological assembly"
    ),
    "biounit_num_proper_ligands": (
        "Number of proper ligands in the biological assembly"
    ),
    "system_protein_chains_total_length": (
        "Total length of all receptor polymer chains in the system"
    ),
    "system_unique_ccd_codes": "Distinct ligand CCD codes in the system",
    "system_proper_unique_ccd_codes": (
        "Distinct CCD codes of proper ligands in the system"
    ),
    "ligand_is_shape_comparable": (
        "Whether the canonical ligand SDF supports finite shape, color, and "
        "SuCOS self-scoring"
    ),
    "ligand_smiles_id": (
        "Integer node ID assigned to this exact canonical SMILES for ligand "
        "similarity scoring"
    ),
    "ligand_smiles_id_1": "Unique-SMILES node ID for the first MMP ligand",
    "ligand_smiles_id_2": "Unique-SMILES node ID for the second MMP ligand",
    "ligand_smiles_1": "Canonical SMILES for the first MMP ligand",
    "ligand_smiles_2": "Canonical SMILES for the second MMP ligand",
    "transformation": "MMP transformation directed from ligand 1 to ligand 2",
    "shared_core_smiles": "Shared MMP core with attachment points marked by *",
    "num_cuts": "Number of attachment points in the shared MMP core",
    "shared_core_num_heavy_atoms": "Number of heavy atoms in the shared MMP core",
    "ligand_1_num_heavy_atoms": "Number of heavy atoms in the first MMP ligand",
    "ligand_2_num_heavy_atoms": "Number of heavy atoms in the second MMP ligand",
    "ligand_1_shared_core_fraction": (
        "Fraction of the first ligand's heavy atoms contained in the shared core"
    ),
    "ligand_2_shared_core_fraction": (
        "Fraction of the second ligand's heavy atoms contained in the shared core"
    ),
    "ligand_max_cofactor_similarity": (
        "Maximum ECFP4/1024 Tanimoto similarity, as a percentage, to any CCD "
        "structure in the cofactor list"
    ),
    "ligand_most_similar_cofactor": (
        "CCD code of the cofactor with maximum ECFP4/1024 Tanimoto similarity"
    ),
    "ligand_is_cofactor_like": (
        "Whether maximum similarity to a listed CCD cofactor is at least 90 percent"
    ),
}

DERIVED_COLUMN_DESCRIPTIONS.update(
    {
        f"system_ligand_has_{name}": description
        for name, description in {
            "lipinski": "Whether the system has a Lipinski ligand",
            "cofactor": "Whether the system has a cofactor ligand",
            "fragment": "Whether the system has a fragment ligand",
            "monosaccharide": (
                "Whether the system has a ligand containing one saccharide unit"
            ),
            "oligosaccharide": (
                "Whether the system has a ligand containing multiple saccharide units"
            ),
            "mononucleotide": (
                "Whether the system has a ligand containing one nucleotide unit"
            ),
            "oligonucleotide": (
                "Whether the system has a ligand containing multiple nucleotide units"
            ),
            "monopeptide": (
                "Whether the system has a ligand containing one peptide unit"
            ),
            "oligopeptide": (
                "Whether the system has a ligand containing multiple peptide units"
            ),
            "artifact": "Whether the system has an artifact ligand",
            "other": "Whether the system has a ligand classified as other",
            "covalent": "Whether the system has a covalent ligand",
            "invalid": "Whether the system has an invalid ligand",
            "ion": "Whether the system has an ion",
        }.items()
    }
)


# Human-readable labels for the fingerprint (chemical) clustering metrics.
# MHFP6: Probst, D. & Reymond, J-L. "A probabilistic molecular fingerprint for
# big data settings." J. Cheminform. 10, 8 (2018). doi:10.1186/s13321-018-0321-8
_METRIC_LABELS = {
    "tanimoto_similarity_ecfp4_1024": "ECFP4/1024 Tanimoto similarity",
    "jaccard_similarity_mhfp6_2048": (
        "MHFP6/2048 MinHash-estimated Jaccard similarity (Probst & Reymond 2018)"
    ),
}
_CHEMICAL_SUMMARY_LABELS = {
    "tanimoto_similarity_ecfp4_1024": "ECFP4/1024 Tanimoto",
    "jaccard_similarity_mhfp6_2048": "MHFP6/2048 Jaccard",
}
for _metric, _column in CHEMICAL_CLUSTER_SUMMARY_COLUMNS.items():
    DERIVED_COLUMN_DESCRIPTIONS[_column] = (
        f"Cluster ID from the 90-percent {_CHEMICAL_SUMMARY_LABELS[_metric]} set "
        "cover; every member has a direct threshold-qualified edge to its "
        "representative"
    )
    DERIVED_COLUMN_DESCRIPTIONS[f"{_column}_num_pdb_ids"] = (
        "Number of distinct PDB entries represented in the ligand's 90-percent "
        f"{_CHEMICAL_SUMMARY_LABELS[_metric]} set-cover cluster"
    )


def get_cluster_column_descriptions(
    plindex: pd.DataFrame,
) -> list[tuple[str, str | None, str | None]]:
    rows: list[tuple[str, str | None, str | None]] = []
    set_cover_columns = [
        c
        for c in plindex.columns
        if c.endswith("__set_cover") and not c.endswith("__directed_set_cover")
    ]
    for column in set_cover_columns:
        parts = column.split("__")
        metric, threshold = parts[:2]
        ligand_level = parts[2] == "ligand"
        level = "ligand-level " if ligand_level else ""
        rows.append(
            (
                column,
                "str",
                f"Cluster ID for {level}set cover built from reciprocal-minimum "
                f"{_METRIC_LABELS.get(metric, metric)} with {threshold} threshold; "
                "each member has a direct threshold-qualified edge to its "
                "representative",
            )
        )
    directed_cover_columns = [
        c for c in plindex.columns if c.endswith("directed_set_cover")
    ]
    for column in directed_cover_columns:
        parts = column.split("__")
        metric, threshold = parts[:2]
        ligand_level = parts[2] == "ligand"
        half_interface = parts[-1].startswith("chain_")
        level = (
            "ligand-level "
            if ligand_level
            else f"{parts[-1].removesuffix('_directed_set_cover').replace('_', ' ')} "
            if half_interface
            else ""
        )
        rows.append(
            (
                column,
                "str",
                f"Cluster ID for {level}directed set cover built from "
                f"{_METRIC_LABELS.get(metric, metric)} with {threshold} threshold; "
                "each member's query-to-centroid score meets the threshold",
            )
        )
    component_columns = [
        column for column in plindex.columns if column.endswith("reciprocal_component")
    ]
    for column in component_columns:
        metric, threshold = column.split("__", maxsplit=2)[:2]
        rows.append(
            (
                column,
                "str | None",
                f"Full-graph component at {metric} {threshold} threshold; an edge "
                "requires similarity in both directions. Connected members may "
                "be linked through other members rather than directly",
            )
        )
    centroid_columns = [
        c
        for c in plindex.columns
        if c.endswith(
            (
                "__set_cover__is_centroid",
                "__directed_set_cover__is_centroid",
            )
        )
    ]
    for column in centroid_columns:
        parts = column.split("__")
        metric, threshold = parts[:2]
        ligand_level = parts[2] == "ligand"
        level = "ligand-level " if ligand_level else ""
        cover_kind = (
            "directed set-cover" if "__directed_set_cover__" in column else "set-cover"
        )
        rows.append(
            (
                column,
                "bool | None",
                f"Whether this row is the published centroid for its {level}"
                f"{cover_kind} cluster built from {metric} with "
                f"{threshold} threshold; missing means the row is outside the "
                "clustering universe",
            )
        )
    directed_coverage_columns = [
        c
        for c in plindex.columns
        if c.endswith(
            (
                "__directed_set_cover__coverage_count",
                "__directed_set_cover__coverage_fraction",
            )
        )
    ]
    for column in directed_coverage_columns:
        parts = column.split("__")
        metric, threshold = parts[:2]
        is_count = column.endswith("__coverage_count")
        quantity = (
            "Number of directed-cover query nodes this ligand could initially cover"
            if is_count
            else "Fraction of its directed weak component this ligand could "
            "initially cover"
        )
        rows.append(
            (
                column,
                "int | None" if is_count else "float | None",
                f"{quantity} at {metric} {threshold} threshold, including "
                "itself; missing means the row is outside the clustering "
                "universe",
            )
        )
    column_order = {column: index for index, column in enumerate(plindex.columns)}
    return sorted(rows, key=lambda row: column_order[row[0]])


@cache
def _model_description_lookup() -> dict[str, str]:
    """Generate descriptions from the annotation models that emit the columns."""
    from plinder.data.annotations.aggregate_annotations import Entry, System
    from plinder.data.annotations.get_ligand_validation import (
        EntryValidation,
        ResidueListValidation,
    )
    from plinder.data.annotations.ligand_utils import Ligand
    from plinder.data.annotations.protein_utils import Chain
    from plinder.data.annotations.utils import DocBaseModel

    descriptions: dict[str, str] = {}
    model_prefixes: list[tuple[type[DocBaseModel], str]] = [
        (Entry, "entry"),
        (EntryValidation, "entry_validation"),
        (System, "system"),
        (Ligand, "ligand"),
        (Chain, "chain"),
    ]
    model_prefixes.extend(
        (Chain, prefix)
        for prefix in [
            "system_protein_chains",
            "system_ligand_chains",
            "ligand_interacting_ligand_chains",
            "ligand_neighboring_ligand_chains",
            "ligand_protein_chains",
        ]
    )
    model_prefixes.extend(
        (ResidueListValidation, f"{prefix}_validation")
        for prefix in [
            "system_pocket",
            "system_ligand",
            "ligand",
            "ligand_pocket",
            "ligand_interacting_ligand_chains",
            "ligand_neighboring_ligand_chains",
            "ligand_protein_chains",
            "system_ligand_chains",
            "system_protein_chains",
        ]
    )
    for model, prefix in model_prefixes:
        for name, _, description in model.document_properties(prefix):
            descriptions[name] = description
    return descriptions


def _base_description_lookup() -> dict[str, str]:
    """Combine model-generated and explicitly derived column descriptions."""
    descriptions: dict[str, str] = {}
    descriptions.update(_model_description_lookup())
    descriptions.update(DERIVED_COLUMN_DESCRIPTIONS)
    return descriptions


def _validate_published_cover_columns(*, table_name: str, names: list[str]) -> None:
    """Reject cluster columns that the current finalizers do not publish."""
    invalid: list[str] = []
    summary_columns = tuple(CHEMICAL_CLUSTER_SUMMARY_COLUMNS.values())
    if table_name == "annotation":
        invalid.extend(
            name
            for name in names
            if "__ligand__" in name or name.startswith(summary_columns)
        )
    elif table_name == "ligand_clusters":
        cover_names = [name for name in names if "__ligand__" in name]
        allowed_fixed = {
            "ligand_id",
            *summary_columns,
            *(f"{column}_num_pdb_ids" for column in summary_columns),
        }
        invalid.extend(
            name
            for name in names
            if name not in allowed_fixed and name not in cover_names
        )
        for name in cover_names:
            metric = name.split("__", maxsplit=1)[0]
            if name.endswith("__reciprocal_component"):
                if _PUBLISHED_LIGAND_COMPONENT_COLUMN.fullmatch(name) is None:
                    invalid.append(name)
            elif "__component" in name or "__community" in name:
                invalid.append(name)
            elif is_chemical_cluster_metric(metric):
                # Chemical metrics publish only reciprocal ligand set covers.
                if "__ligand__set_cover" not in name:
                    invalid.append(name)
            elif "__set_cover" in name and "__directed_set_cover" not in name:
                invalid.append(name)
    elif table_name == "interface_annotations":
        invalid.extend(
            name
            for name in names
            if name.startswith(("interface_qcov__", "interface_side_qcov__"))
        )
    elif table_name == "interface_clusters":
        cover_names = [
            name
            for name in names
            if name.startswith(("interface_qcov__", "interface_side_qcov__"))
        ]
        invalid.extend(
            name for name in names if name != "system_id" and name not in cover_names
        )
        invalid.extend(
            name
            for name in cover_names
            if _PUBLISHED_INTERFACE_COVER_COLUMN.fullmatch(name) is None
        )
    if invalid:
        raise ValueError(
            f"release table {table_name!r} has cover columns that are not "
            f"published by the current pipeline: {invalid}"
        )


def _validate_table_column_ownership(*, table_name: str, names: list[str]) -> None:
    """Reject columns that belong to another release table."""
    from plinder.data.pipeline.collate import (
        SYSTEM_VALIDATION_PREFIXES,
        _is_retired_annotation_column,
    )

    if table_name == "system_validation":
        misplaced = sorted(
            name
            for name in names
            if name != "system_id" and not name.startswith(SYSTEM_VALIDATION_PREFIXES)
        )
        if misplaced:
            raise ValueError(
                "release table 'system_validation' has non-validation columns: "
                f"{misplaced}"
            )
        return
    if table_name != "annotation":
        return
    repeated_entry_columns = sorted(
        name for name in names if name.startswith("entry_") and name != "entry_pdb_id"
    )
    if repeated_entry_columns:
        raise ValueError(
            "release table 'annotation' repeats columns owned by "
            f"'entry_metadata': {repeated_entry_columns}"
        )
    misplaced = sorted(name for name in names if _is_retired_annotation_column(name))
    if misplaced:
        raise ValueError(
            "release table 'annotation' contains columns owned by sidecars or "
            f"retired fields: {misplaced}"
        )


def get_table_column_descriptions(
    *, table_name: str, schema: pa.Schema
) -> pd.DataFrame:
    """Build ordered descriptions for exactly the columns in one release table.

    The Arrow schema supplies the published names, order, and data types.  A
    missing prose description is an error so documentation cannot silently lag
    behind a release table.
    """
    if table_name not in RELEASE_TABLES:
        choices = ", ".join(sorted(RELEASE_TABLES))
        raise KeyError(f"unknown release table {table_name!r}; choose from: {choices}")

    fields = list(schema)
    names = [field.name for field in fields]
    _validate_table_column_ownership(table_name=table_name, names=names)
    _validate_published_cover_columns(table_name=table_name, names=names)
    descriptions = _base_description_lookup()
    cluster_rows = get_cluster_column_descriptions(pd.DataFrame(columns=names))
    descriptions.update(
        {
            name: description
            for name, _, description in cluster_rows
            if description is not None
        }
    )
    missing = [name for name in names if name not in descriptions]
    if missing:
        raise ValueError(
            f"release table {table_name!r} has undocumented columns: {missing}"
        )
    return pd.DataFrame(
        {
            "Name": names,
            "Type": [str(field.type) for field in fields],
            "Description": [descriptions[name] for name in names],
        }
    )


def get_column_descriptions(
    table_name: str,
    *,
    description_dir: Path = TABLE_TSV_DIR,
) -> pd.DataFrame:
    """Read the checked-in descriptions for one release parquet table."""
    if table_name not in RELEASE_TABLES:
        choices = ", ".join(sorted(RELEASE_TABLES))
        raise KeyError(f"unknown release table {table_name!r}; choose from: {choices}")
    path = description_dir / f"{table_name}.tsv"
    if not path.is_file():
        raise FileNotFoundError(f"missing release column descriptions: {path}")
    frame = pd.read_csv(path, sep="\t")
    if frame["Name"].duplicated().any():
        duplicates = frame.loc[frame["Name"].duplicated(), "Name"].tolist()
        raise ValueError(f"duplicate descriptions in {path}: {duplicates}")
    return frame


def write_column_descriptions(
    *,
    data_dir: Path,
    output_dir: Path = TABLE_TSV_DIR,
) -> None:
    """Write one complete description TSV per published parquet table.

    TODO: the checked-in TSVs are hand-edited; nothing regenerates them or checks
    their prose against the model descriptions. Discuss: build from the static
    schemas already in code, add a parity test, run as a pre-commit hook.
    """
    release = PlinderRelease(data_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    expected: set[Path] = set()
    for table_name, table in RELEASE_TABLES.items():
        output_path = output_dir / f"{table_name}.tsv"
        expected.add(output_path)
        try:
            table_path = release.fetch(str(table["artifact"]))
        except FileNotFoundError:
            if not table.get("optional"):
                raise
            continue
        descriptions = get_table_column_descriptions(
            table_name=table_name,
            schema=(
                ds.dataset(table_path, format="parquet").schema
                if table_path.is_dir()
                else pq.read_schema(table_path)
            ),
        )
        descriptions.to_csv(output_path, sep="\t", index=False)
    for stale in output_dir.glob("*.tsv"):
        if stale not in expected:
            stale.unlink()
