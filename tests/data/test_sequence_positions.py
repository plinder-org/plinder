# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
from __future__ import annotations

from pathlib import Path

import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
import pytest

from plinder.core.structure.atoms import residue_one_letter_code, resn2seq
from plinder.data.annotations.cif_utils import get_label_asym_sequences
from plinder.data.annotations.protein_utils import Chain, get_seqres_from_cif


def sequence_block():
    block = pdbx.CIFBlock()
    block["struct_asym"] = pdbx.CIFCategory({"id": ["A", "B"], "entity_id": ["1", "1"]})
    block["entity_poly"] = pdbx.CIFCategory(
        {
            "entity_id": ["1"],
            "type": ["polypeptide(L)"],
            "pdbx_strand_id": ["Y,Z"],
            "pdbx_seq_one_letter_code_can": ["ATYGGMS"],
            "pdbx_seq_one_letter_code": ["A(CRO)G(MSE)(SEP)"],
        }
    )
    block["entity_poly_seq"] = pdbx.CIFCategory(
        {
            "entity_id": ["1"] * 5,
            "num": [1, 2, 3, 4, 5],
            "mon_id": ["ALA", "CRO", "GLY", "MSE", "SEP"],
        }
    )
    return block


@pytest.mark.parametrize(
    "monomer,expected",
    [
        ("CRO", "X"),
        ("ALA", "A"),
        ("MSE", "M"),
        ("SEP", "S"),
        ("DA", "A"),
        ("PSU", "U"),
        ("UNKNOWN", "X"),
    ],
)
def test_one_character_per_monomer(monomer, expected):
    assert residue_one_letter_code(monomer) == expected


def test_seqres_positions_do_not_expand_composite_residues():
    block = sequence_block()
    assert get_label_asym_sequences(block) == {"A": "AXGMS", "B": "AXGMS"}
    assert get_seqres_from_cif(block) == {"Y": "AXGMS", "Z": "AXGMS"}
    assert block["entity_poly"]["pdbx_seq_one_letter_code_can"].as_item() == "ATYGGMS"
    assert get_label_asym_sequences(block, "pdbx_seq_one_letter_code") == {
        "A": "A(CRO)G(MSE)(SEP)",
        "B": "A(CRO)G(MSE)(SEP)",
    }
    assert resn2seq(["ALA", "CRO", "GLY", "MSE", "SEP"]) == "AXGMS"
    from plinder.core.scores.custom import _protein_asym_sequences

    assert _protein_asym_sequences(block) == {"A": "AXGMS", "B": "AXGMS"}


def test_seqres_gaps_and_microheterogeneity_preserve_positions():
    block = sequence_block()
    block["entity_poly_seq"] = pdbx.CIFCategory(
        {
            "entity_id": ["1"] * 5,
            "num": [1, 1, 3, 3, 4],
            "mon_id": ["ALA", "DAL", "SER", "THR", "GLY"],
        }
    )
    assert get_label_asym_sequences(block)["A"] == "AXXG"


def test_simple_canonical_sequence_without_monomer_table_is_preserved():
    block = sequence_block()
    del block["entity_poly_seq"]
    del block["entity_poly"]["pdbx_seq_one_letter_code"]
    block["entity_poly"]["pdbx_seq_one_letter_code_can"] = pdbx.CIFColumn(["ACG"])
    assert get_label_asym_sequences(block)["A"] == "ACG"


def test_noncanonical_tokens_preserve_positions_without_monomer_table():
    block = sequence_block()
    del block["entity_poly_seq"]
    assert get_label_asym_sequences(block)["A"] == "AXGMS"


def test_in_position_deposited_letters_are_preserved():
    block = sequence_block()
    block["entity_poly"]["pdbx_seq_one_letter_code_can"] = pdbx.CIFColumn(["AXGXX"])
    assert get_label_asym_sequences(block)["A"] == "AXGXX"


def test_resolved_residue_annotations_do_not_expand_cro():
    atoms = struc.AtomArray(3)
    atoms.chain_id[:] = "A"
    atoms.res_id[:] = [1, 2, 3]
    atoms.res_name[:] = ["ALA", "CRO", "GLY"]
    atoms.atom_name[:] = "CA"
    atoms.element[:] = "C"
    chain = Chain.from_cif_data(
        "A",
        sequence_block(),
        atoms,
        5,
        entity_id="1",
        auth_id="Y",
        chain_type_str="polypeptide(L)",
        residue_author_ids={},
        unresolved_atoms={},
    )
    assert [r.one_letter_code for r in chain.residues.values()] == ["A", "X", "G"]
    assert chain.residue_index_to_number == {0: 1, 1: 2, 2: 3}

    from plinder.core.scores.custom import _resolved_protein_sequence
    from plinder.data.annotations.aggregate_annotations import (
        _sequence_from_coordinates,
    )

    assert _resolved_protein_sequence(atoms, context="CRO test") == "AXG"
    assert _sequence_from_coordinates(atoms) == "AXG"

    from plinder.core.structure.structure import Structure

    structure = Structure.model_construct(
        id="CRO", protein_path=Path("unused.cif"), protein_atom_array=atoms
    )
    structure.load_sequence()
    assert structure.protein_sequence == {"A": "AXG"}
