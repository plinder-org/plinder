# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
from __future__ import annotations

import pyarrow as pa
import pyarrow.parquet as pq

from plinder.data.annotations.aggregate_annotations import Entry
from plinder.data.annotations.cif_utils import read_mmcif_file
from plinder.data.annotations.interface_utils import INTERFACE_ANNOTATION_SCHEMA
from plinder.data.annotations.ligand_utils import Ligand
from plinder.data.annotations.protein_utils import Chain, Residue, get_modified_residues
from plinder.data.get_system_annotations import GetPlinderAnnotation
from plinder.data.pipeline.collate import ENTRY_CHAIN_SCHEMA

CIF_6M92 = "xx/pdb_00006m92/pdb_00006m92_xyz-enrich.cif.gz"


def test_pocket_modifications_are_local_and_instance_aware(monkeypatch):
    monkeypatch.setattr("plinder.data.annotations.ligand_utils.BINDING_AFFINITY", {})
    receptor = Chain(
        asym_id="R",
        auth_id="Y",
        entity_id="1",
        chain_type_str="polypeptide(L)",
        residues={
            number: Residue(
                chain="R",
                index=number - 1,
                number=number,
                auth_number=str(number),
                one_letter_code="X",
                name=name,
                chem_type="Peptide Linking",
            )
            for number, name in [(1, "ALA"), (2, "CRO"), (3, "MSE"), (9, "SEP")]
        },
        length=9,
        num_unresolved_residues=5,
        modified_residues=[
            "2A:CRO:R:2>THR,TYR,GLY",
            "3:MSE:R:3>MET",
            "9:SEP:R:9>SER",
            "1:MSE:R:1>MET",  # An unresolved alternative, not the selected ALA.
        ],
    )
    ligand = Ligand(
        pdb_id="test",
        biounit_id="1",
        asym_id="L",
        instance=1,
        neighboring_residues={"1.R": [1, 2, 2], "2.R": [2]},
        interacting_residues={"1.R": [2, 3]},
    )
    expected = [
        "2A:CRO:1.R:2>THR,TYR,GLY",
        "2A:CRO:2.R:2>THR,TYR,GLY",
        "3:MSE:1.R:3>MET",
    ]
    assert ligand.get_pocket_modifications({"R": receptor}) == expected
    # Exercise the flat export, independent of chain-summary formatting.
    monkeypatch.setattr(Ligand, "format_chains", lambda *_args: {})
    monkeypatch.setattr(Ligand, "format_residues", lambda *_args: {})
    chains = {"R": receptor, "L": receptor.model_copy(update={"asym_id": "L"})}
    row = ligand.format(chains)
    assert row["ligand_pocket_modified_residues"] == expected
    assert row["ligand_pocket_num_modified_residues"] == 3
    descriptions = {
        name: dtype for name, dtype, _ in Ligand.document_properties("ligand")
    }
    assert descriptions["ligand_pocket_modified_residues"] == "list[str]"
    assert descriptions["ligand_pocket_num_modified_residues"] == "int"
    # A modified chain with no modified pocket positions must not be flagged.
    ligand = Ligand(
        pdb_id="test",
        biounit_id="1",
        asym_id="L",
        instance=1,
        neighboring_residues={"1.R": [1]},
    )
    assert ligand.get_pocket_modifications(chains) == []


def test_modified_residues_come_from_seqres_with_deposited_parent(test_dir):
    block = list(read_mmcif_file(test_dir / CIF_6M92).values())[0]

    assert get_modified_residues(block) == {"C": ["33:SEP:C:18>SER (modified residue)"]}


def test_modified_residues_fall_back_to_the_ccd_parent(test_dir):
    block = list(read_mmcif_file(test_dir / CIF_6M92).values())[0]
    assert "pdbx_struct_mod_residue" in block
    del block["pdbx_struct_mod_residue"]

    assert get_modified_residues(block) == {"C": ["33:SEP:C:18>SER"]}


def test_entry_chain_table_carries_modifications_and_noncanonical_sequence(
    test_dir, tmp_path
):
    entry = Entry.from_cif_file(test_dir / CIF_6M92, include_interfaces=False)

    assert entry.chains["C"].modified_residues == ["33:SEP:C:18>SER (modified residue)"]
    assert entry.chains["A"].modified_residues == []
    assert entry.chain_to_seqres["C"][17] == "S"
    assert "(SEP)" in entry.chain_to_seqres_noncanonical["C"]
    assert "(" not in entry.chain_to_seqres_noncanonical["A"]

    frame = entry.chains_to_df()
    table = pa.Table.from_pandas(frame, schema=ENTRY_CHAIN_SCHEMA, preserve_index=False)
    rows = {row["chain_asym_id"]: row for row in table.to_pylist()}
    assert rows["C"]["chain_modified_residues"] == [
        "33:SEP:C:18>SER (modified residue)"
    ]
    assert (
        rows["C"]["chain_sequence_noncanonical"]
        == entry.chain_to_seqres_noncanonical["C"]
    )
    assert rows["A"]["chain_modified_residues"] == []
    for row in rows.values():
        assert row["chain_unresolved_fraction"] == (
            row["chain_num_unresolved_residues"] / row["chain_length"]
        )

    # Exercise the actual ingest writer, not just the in-memory export.
    annotator = GetPlinderAnnotation(test_dir / CIF_6M92, "", save_folder=tmp_path)
    annotator.entry = entry
    annotator._write_shared_sidecars(
        tmp_path, pa.Table.from_batches([], schema=INTERFACE_ANNOTATION_SCHEMA)
    )
    stored = pq.read_table(tmp_path / "entry_chains.parquet")
    assert stored["chain_unresolved_fraction"].type == pa.float64()
    assert (
        stored["chain_unresolved_fraction"].to_pylist()
        == frame["chain_unresolved_fraction"].tolist()
    )
