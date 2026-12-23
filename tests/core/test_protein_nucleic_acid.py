from pathlib import Path
from types import SimpleNamespace

import biotite.structure as struc
import numpy as np
import pandas as pd
import pytest

from plinder.core import (
    PlinderProteinNucleicAcidComplex,
    PlinderRelease,
    protein_nucleic_acid_contacts,
    query_protein_nucleic_acid_assemblies,
    query_protein_nucleic_acid_contacts,
    query_table,
)
from plinder.data.annotations.cif_utils import read_mmcif_file


@pytest.mark.parametrize("explicit_release", [True, False])
def test_whole_contact_table_requires_manifest_shards(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, explicit_release: bool, pna_cache
) -> None:
    import plinder.core.release as release_module
    from plinder.core.utils import cpl

    monkeypatch.setenv("PLINDER_OFFLINE", "true")
    config = SimpleNamespace(data=SimpleNamespace(plinder_dir=tmp_path))
    monkeypatch.setattr(release_module, "get_config", lambda: config)
    monkeypatch.setattr(cpl, "get_config", lambda: config)
    release = PlinderRelease(tmp_path if explicit_release else None)
    _, directory, write_shard = pna_cache
    write_shard("le")
    pd.DataFrame({"entry_pdb_id": ["4zzz"]}).to_parquet(directory / "zz.parquet")

    assert query_protein_nucleic_acid_contacts("2leb", release=release)[
        "entry_pdb_id"
    ].tolist() == ["2leb"]
    with pytest.raises(FileNotFoundError, match=r"xy\.parquet"):
        query_protein_nucleic_acid_contacts("3xyz", release=release)
    with pytest.raises(FileNotFoundError, match=r"Incomplete.*xy\.parquet"):
        query_table(
            "protein_nucleic_acid_contacts",
            filters=[("entry_pdb_id", "==", "3xyz")],
            release=release,
        )

    write_shard("xy")
    assert set(
        query_table("protein_nucleic_acid_contacts", release=release)["entry_pdb_id"]
    ) == {"2leb", "3xyz"}
    assert (directory / "zz.parquet").exists()


@pytest.mark.parametrize("stale", ["input", "count", "revision", "cutoff"])
def test_pna_reads_reject_stale_shards_but_keep_selective_reads(
    tmp_path: Path, pna_cache, stale: str
) -> None:
    _, _, write_shard = pna_cache
    release = PlinderRelease(tmp_path)
    write_shard("le")
    write_shard("xy", stale=stale)

    assert query_protein_nucleic_acid_contacts("2leb", release=release)[
        "entry_pdb_id"
    ].tolist() == ["2leb"]
    with pytest.raises(ValueError, match=r"Stale PNA contact shard .*xy.parquet"):
        query_table("protein_nucleic_acid_contacts", release=release)
    with pytest.raises(ValueError, match=r"Stale PNA contact shard .*xy.parquet"):
        query_protein_nucleic_acid_contacts("3xyz", release=release)


def test_contact_distances_and_atom_regions() -> None:
    atoms = struc.array(
        [
            struc.Atom(
                [0, 0, 0],
                chain_id="1.A",
                res_id=2,
                res_name="ARG",
                atom_name="N",
                element="N",
            ),
            struc.Atom(
                [1, 0, 0],
                chain_id="1.A",
                res_id=2,
                res_name="ARG",
                atom_name="CA",
                element="C",
            ),
            struc.Atom(
                [0, 0, 0],
                chain_id="2.A",
                res_id=2,
                res_name="ARG",
                atom_name="N",
                element="N",
            ),
            struc.Atom(
                [4, 0, 0],
                chain_id="1.B",
                res_id=8,
                res_name="U",
                atom_name="O4",
                element="O",
            ),
            struc.Atom(
                [5, 0, 0],
                chain_id="1.B",
                res_id=8,
                res_name="U",
                atom_name="C1*",
                element="C",
            ),
            struc.Atom(
                [5.5, 0, 0],
                chain_id="1.B",
                res_id=8,
                res_name="U",
                atom_name="X2",
                element="C",
            ),
            struc.Atom(
                [0.5, 0, 0],
                chain_id="1.B",
                res_id=8,
                res_name="U",
                atom_name="H2",
                element="H",
            ),
            struc.Atom(
                [2, 1, 0],
                chain_id="1.B",
                res_id=9,
                res_name="U",
                atom_name="P",
                element="P",
            ),
            struc.Atom(
                [9, 0, 0],
                chain_id="1.B",
                res_id=9,
                res_name="U",
                atom_name="O4",
                element="O",
            ),
            struc.Atom(
                [np.nan, 0, 0],
                chain_id="1.B",
                res_id=10,
                res_name="U",
                atom_name="N1",
                element="N",
            ),
        ]
    )
    rows = protein_nucleic_acid_contacts(
        atoms, protein_chains=["1.A", "2.A"], nucleic_acid_chains=["1.B"]
    )
    assert rows[["protein_chain", "nucleic_acid_label_seq_id"]].values.tolist() == [
        ["1.A", 8],
        ["1.A", 9],
        ["2.A", 8],
        ["2.A", 9],
    ]
    assert rows.iloc[0][
        ["min_distance", "base_distance", "backbone_distance", "other_distance"]
    ].tolist() == [3, 3, 4, 4.5]
    assert pd.isna(rows.iloc[1].base_distance)
    assert rows.iloc[1].backbone_distance == pytest.approx(np.sqrt(2))
    assert pd.isna(rows.iloc[2].backbone_distance)
    assert rows.iloc[2].base_distance == 4
    assert protein_nucleic_acid_contacts(
        atoms, protein_chains=["1.A"], nucleic_acid_chains=["1.B"], cutoff=0.2
    ).empty
    with pytest.raises(ValueError, match="disjoint"):
        protein_nucleic_acid_contacts(
            atoms, protein_chains=["1.A"], nucleic_acid_chains=["1.A"]
        )
    with pytest.raises(ValueError, match="finite positive"):
        protein_nucleic_acid_contacts(
            atoms, protein_chains=["1.A"], nucleic_acid_chains=["1.B"], cutoff=np.nan
        )


@pytest.mark.parametrize(
    ("entry", "protein", "nucleic_acid", "nucleic_acid_type"),
    [("2leb", "A", ("B",), "rna"), ("8ufz", "F", ("A", "B"), "dna")],
)
def test_assembly_discovery_and_export(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    entry: str,
    protein: str,
    nucleic_acid: tuple[str, ...],
    nucleic_acid_type: str,
) -> None:
    monkeypatch.setenv("PLINDER_OFFLINE", "true")
    chain_ids = [protein, *nucleic_acid]
    index = tmp_path / "index"
    index.mkdir()
    pd.DataFrame(
        {
            "entry_pdb_id": entry,
            "chain_asym_id": chain_ids,
            "chain_receptor_type": [
                "protein",
                *([nucleic_acid_type] * len(nucleic_acid)),
            ],
        }
    ).to_parquet(index / "entry_chains.parquet")
    pd.DataFrame(
        {
            "entry_pdb_id": entry,
            "chain_asym_id": [*chain_ids, protein],
            "biounit_id": ["1"] * len(chain_ids) + ["2"],
            "chain_instance": [f"1.{chain}" for chain in [*chain_ids, protein]],
            # Short oligos can be classified as ligands but are still polymers.
            "chain_role": ["receptor", *(["ligand"] * len(nucleic_acid)), "receptor"],
        }
    ).to_parquet(index / "entry_biounit_chains.parquet")
    release = PlinderRelease(data_dir=tmp_path)
    found = query_protein_nucleic_acid_assemblies(entry.upper(), release=release)
    assert found["biounit_id"].tolist() == ["1"]
    assert found.iloc[0].protein_chains == (f"1.{protein}",)
    assert found.iloc[0].nucleic_acid_chains == tuple(f"1.{x}" for x in nucleic_acid)
    assert query_protein_nucleic_acid_assemblies([], release=release).empty
    assert query_protein_nucleic_acid_assemblies("1abc", release=release).empty
    bad = PlinderProteinNucleicAcidComplex(entry, "2", release=release)
    with pytest.raises(ValueError, match="not an indexed"):
        _ = bad.chains

    fixture = (
        Path(__file__).resolve().parents[1]
        / "test_data/xx"
        / f"pdb_0000{entry}"
        / f"pdb_0000{entry}_xyz-enrich.cif.gz"
    )
    complex_ = PlinderProteinNucleicAcidComplex(
        entry, "1", release=release, source_mmcif=fixture
    )
    rows = complex_.contacts()
    assert len(rows) > 0
    assert rows["entry_pdb_id"].unique().tolist() == [entry]
    assert rows["min_distance"].le(4.5).all()
    assert rows["base_distance"].notna().any()
    assert rows["backbone_distance"].notna().any()
    assert set(rows["protein_chain"]) == {f"1.{protein}"}
    assert set(rows["nucleic_acid_chain"]) <= {f"1.{x}" for x in nucleic_acid}
    out = complex_.write_cif(tmp_path / "complex.cif")
    result = next(iter(read_mmcif_file(out).values()))
    assert set(result["atom_site"]["label_asym_id"].as_array()) == {
        f"1.{x}" for x in chain_ids
    }
    with pytest.raises(FileExistsError):
        complex_.write_cif(out)
