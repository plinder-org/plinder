# Copyright (c) 2026, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""Discover protein–nucleic-acid assemblies and compute geometric contacts."""

from __future__ import annotations

from collections.abc import Iterable
from functools import cached_property
from math import isfinite, sqrt
from pathlib import Path

import biotite.structure as struc
import duckdb
import numpy as np
import pandas as pd

from plinder.core.index.query import Filter, query_table
from plinder.core.release import PlinderRelease
from plinder.core.utils.config import get_config
from plinder.core.utils.io import get_pdb_mmcif
from plinder.data.annotations.cif_utils import build_biounit, read_mmcif_file
from plinder.data.annotations.save_utils import save_cif_file

_KEYS = ["entry_pdb_id", "biounit_id"]
PROTEIN_NUCLEIC_ACID_CONTACT_CUTOFF = 4.5
_CHAIN_TYPES = ("protein", "dna", "rna", "dna+rna")
_DISCOVERY_COLUMNS = [*_KEYS, "protein_chains", "nucleic_acid_chains"]
_PARTICIPANT_COLUMNS = [
    *_KEYS,
    "chain_instance",
    "chain_asym_id",
    "chain_receptor_type",
    "chain_role",
]
_CONTACT_TYPES = {
    "protein_chain": "string",
    "protein_label_seq_id": "int64",
    "protein_res_name": "string",
    "nucleic_acid_chain": "string",
    "nucleic_acid_label_seq_id": "int64",
    "nucleic_acid_res_name": "string",
    "min_distance": "float64",
    "base_distance": "float64",
    "backbone_distance": "float64",
    "other_distance": "float64",
}
_BACKBONE = frozenset(
    {
        "P",
        "OP1",
        "OP2",
        "OP3",
        "O1P",
        "O2P",
        "O3P",
        "C1'",
        "C2'",
        "C3'",
        "C4'",
        "C5'",
        "O2'",
        "O3'",
        "O4'",
        "O5'",
    }
)
_BASE = frozenset(
    {
        "N1",
        "N2",
        "N3",
        "N4",
        "N6",
        "N7",
        "N9",
        "C2",
        "C4",
        "C5",
        "C6",
        "C7",
        "C8",
        "C5M",
        "O2",
        "O4",
        "O6",
    }
)


def _atom_region(atom_name: str) -> int:
    name = atom_name.strip().upper().replace("*", "'")
    if name in _BASE:
        return 0
    if name in _BACKBONE:
        return 1
    # Nonstandard atoms cannot always be classified by name alone.
    return 2


def query_protein_nucleic_acid_assemblies(
    entry_pdb_ids: Iterable[str] | str | None = None,
    *,
    release: PlinderRelease | None = None,
) -> pd.DataFrame:
    """List biological assemblies containing protein and DNA/RNA chains.

    Chain lists use PLINDER assembly-instance IDs (e.g. `1.A`). This is
    discovery by chain composition; the chains need not be in contact.
    Short polymers indexed with a ligand role are included.
    """
    entries = (
        None
        if entry_pdb_ids is None
        else sorted(
            {
                pdb_id.strip().lower()
                for pdb_id in (
                    [entry_pdb_ids] if isinstance(entry_pdb_ids, str) else entry_pdb_ids
                )
            }
        )
    )
    if entries == []:
        return pd.DataFrame(columns=_DISCOVERY_COLUMNS)
    # Select the chain type from the entry-chain metadata via the registered join.
    filters: list[Filter | list[Filter]] = [
        ("chain_receptor_type", "in", list(_CHAIN_TYPES))
    ]
    if entries is not None:
        filters.append(("entry_pdb_id", "in", entries))
    chains = query_table(
        "entry_biounit_chains",
        columns=[*_KEYS, "chain_instance", "chain_receptor_type"],
        filters=filters,
        release=release,
    )
    if chains.empty:
        return pd.DataFrame(columns=_DISCOVERY_COLUMNS)
    is_protein = chains["chain_receptor_type"].eq("protein")
    protein = chains.loc[is_protein].groupby(_KEYS)["chain_instance"].agg(tuple)
    nucleic_acid = chains.loc[~is_protein].groupby(_KEYS)["chain_instance"].agg(tuple)
    matches = protein.to_frame("protein_chains").join(
        nucleic_acid.rename("nucleic_acid_chains"), how="inner"
    )
    for col in ("protein_chains", "nucleic_acid_chains"):
        matches[col] = matches[col].map(lambda values: tuple(sorted(set(values))))
    return matches.reset_index()


def protein_nucleic_acid_contacts(
    atoms: struc.AtomArray,
    *,
    protein_chains: Iterable[str],
    nucleic_acid_chains: Iterable[str],
    cutoff: float = PROTEIN_NUCLEIC_ACID_CONTACT_CUTOFF,
) -> pd.DataFrame:
    """Calculate one row per resolved protein-residue/nucleotide contact.

    Pass a single assembled model with unique chain-instance IDs and
    mmCIF label sequence IDs in `res_id`. A pair is included if any two
    observed heavy atoms are within `cutoff` Å (inclusive). Per-region
    distance fields are null when no atom of that region is within the
    cutoff. These are geometric distances, not inferred hydrogen bonds.
    """
    if not isfinite(cutoff) or cutoff <= 0:
        raise ValueError("cutoff must be a finite positive distance in Angstroms")
    protein_set, na_set = set(protein_chains), set(nucleic_acid_chains)
    if protein_set & na_set:
        raise ValueError("protein and nucleic-acid chain selections must be disjoint")
    observed = (
        np.isfinite(atoms.coord).all(axis=1)
        & ~np.isin(np.char.upper(atoms.element), ["H", "D", "T"])
        & (atoms.res_id > 0)
    )
    protein = atoms[observed & np.isin(atoms.chain_id, list(protein_set))]
    nucleic_acid = atoms[observed & np.isin(atoms.chain_id, list(na_set))]
    if not len(protein) or not len(nucleic_acid):
        return pd.DataFrame(columns=list(_CONTACT_TYPES)).astype(_CONTACT_TYPES)
    regions = [_atom_region(name) for name in nucleic_acid.atom_name]

    def residue_ids(array: struc.AtomArray) -> list[tuple[str, int, str]]:
        return [
            (str(chain), int(residue), str(name))
            for chain, residue, name in zip(
                array.chain_id, array.res_id, array.res_name, strict=True
            )
        ]

    protein_ids, na_ids = residue_ids(protein), residue_ids(nucleic_acid)
    cell_list = struc.CellList(nucleic_acid, cell_size=cutoff)
    minima: dict[tuple[tuple[str, int, str], tuple[str, int, str]], list[float]] = {}
    # One query atom at a time avoids a dense protein-by-nucleotide distance matrix
    # and bounds intermediate storage even for ribosome-sized assemblies.
    squared_cutoff = cutoff**2
    target_coords = nucleic_acid.coord.astype(np.float64)
    for i, coord in enumerate(protein.coord):
        near = np.asarray(cell_list.get_atoms(coord, radius=cutoff), dtype=int)
        near = near[near >= 0]
        if not len(near):
            continue
        deltas = target_coords[near] - coord
        squared = np.einsum("ij,ij->i", deltas, deltas)
        for j, distance in zip(near, squared, strict=True):
            if distance > squared_cutoff:
                continue
            key = (protein_ids[i], na_ids[j])
            if key not in minima:
                minima[key] = [float("inf")] * 3
            region = regions[j]
            minima[key][region] = min(minima[key][region], float(distance))
    rows = [
        (
            *protein_id,
            *na_id,
            sqrt(min(squared_by_region)),
            *(
                sqrt(value) if isfinite(value) else np.nan
                for value in squared_by_region
            ),
        )
        for (protein_id, na_id), squared_by_region in sorted(minima.items())
    ]
    return pd.DataFrame(rows, columns=list(_CONTACT_TYPES)).astype(_CONTACT_TYPES)


def _with_assembly_ids(
    rows: pd.DataFrame, entry_pdb_id: str, biounit_id: str
) -> pd.DataFrame:
    rows.insert(0, "biounit_id", pd.array([biounit_id] * len(rows), dtype="string"))
    rows.insert(0, "entry_pdb_id", pd.array([entry_pdb_id] * len(rows), dtype="string"))
    rows.insert(
        2,
        "pna_id",
        f"pna:{entry_pdb_id}__{biounit_id}__" + rows["nucleic_acid_chain"],
    )
    return rows


def query_protein_nucleic_acid_contacts(
    entry_pdb_ids: Iterable[str] | str,
    *,
    release: PlinderRelease | None = None,
) -> pd.DataFrame:
    """Read the published 4.5 Å contacts, fetching only the requested entry shards.

    Unlike `PlinderProteinNucleicAcidComplex.contacts()`, this does not
    download source structures or reconstruct an assembly.
    """
    release = release or PlinderRelease()
    values = [entry_pdb_ids] if isinstance(entry_pdb_ids, str) else entry_pdb_ids
    entries = sorted({entry.strip().lower() for entry in values})
    paths: list[str] = []
    if entries:
        manifest = release.fetch("protein_nucleic_acid_contact_manifest")
        available = set(pd.read_parquet(manifest, columns=["shard"])["shard"])
        requested = {entry[1:3] for entry in entries} & available
        paths = [
            str(release.fetch("protein_nucleic_acid_contact_shard", shard=shard))
            for shard in sorted(requested)
        ]
    if not paths:
        return _with_assembly_ids(
            pd.DataFrame(columns=list(_CONTACT_TYPES)).astype(_CONTACT_TYPES), "", ""
        )
    with duckdb.connect() as db:
        return db.execute(
            """SELECT * FROM read_parquet(?)
            WHERE entry_pdb_id IN (SELECT unnest(?))""",
            [paths, entries],
        ).fetch_df()


class PlinderProteinNucleicAcidComplex:
    """Access the protein and DNA/RNA chains of one indexed biological assembly."""

    def __init__(
        self,
        entry_pdb_id: str,
        biounit_id: str,
        *,
        release: PlinderRelease | None = None,
        source_mmcif: Path | str | None = None,
    ) -> None:
        self.entry_pdb_id = entry_pdb_id.strip().lower()
        self.biounit_id = str(biounit_id)
        self.release = release or PlinderRelease()
        self.source_mmcif = Path(source_mmcif) if source_mmcif is not None else None

    @cached_property
    def chains(self) -> pd.DataFrame:
        """Chain instances, source asym IDs, polymer categories, and assembly roles."""
        rows = query_table(
            "entry_biounit_chains",
            columns=_PARTICIPANT_COLUMNS,
            filters=[
                ("entry_pdb_id", "==", self.entry_pdb_id),
                ("biounit_id", "==", self.biounit_id),
                ("chain_receptor_type", "in", list(_CHAIN_TYPES)),
            ],
            release=self.release,
        )
        protein = rows["chain_receptor_type"].eq("protein")
        if not protein.any() or not (~protein).any():
            raise ValueError(
                f"{self.entry_pdb_id} assembly {self.biounit_id} is not an "
                "indexed protein–nucleic-acid assembly"
            )
        return rows.sort_values("chain_instance", ignore_index=True)

    @cached_property
    def protein_chains(self) -> tuple[str, ...]:
        """Assembly-instance IDs of the protein chains."""
        selected = self.chains["chain_receptor_type"].eq("protein")
        return tuple(self.chains.loc[selected, "chain_instance"])

    @cached_property
    def nucleic_acid_chains(self) -> tuple[str, ...]:
        """Assembly-instance IDs of the DNA/RNA chains."""
        selected = ~self.chains["chain_receptor_type"].eq("protein")
        return tuple(self.chains.loc[selected, "chain_instance"])

    @cached_property
    def source_mmcif_path(self) -> Path:
        """Follow the release's mmCIF revision, unless a local path was supplied."""
        if self.source_mmcif is not None:
            return self.source_mmcif
        cache_dir = (
            Path(self.release.data_dir) / get_config().data.source_mmcifs
            if self.release.data_dir is not None
            else None
        )
        return get_pdb_mmcif(
            self.entry_pdb_id,
            cache_dir=cache_dir,
            manifest_path=self.release.fetch("entry_sources"),
        )

    @cached_property
    def atom_array(self) -> struc.AtomArray:
        """Reconstruct the indexed polymer chains, using model 1 and one altloc."""
        chains = set(self.protein_chains + self.nucleic_acid_chains)
        assembly = build_biounit(
            read_mmcif_file(self.source_mmcif_path), self.biounit_id
        )
        missing = chains.difference(assembly.chain_id)
        if missing:
            raise ValueError(
                f"Indexed assembly chains missing in source mmCIF: {sorted(missing)}"
            )
        return assembly[np.isin(assembly.chain_id, sorted(chains))]

    def write_cif(self, output: Path | str, *, overwrite: bool = False) -> Path:
        """Write the reconstructed protein and DNA/RNA chains as mmCIF."""
        path = Path(output)
        if path.exists() and not overwrite:
            raise FileExistsError(f"Refusing to overwrite {path}")
        atoms = self.atom_array
        source = read_mmcif_file(self.source_mmcif_path)
        source_asym_ids = dict(
            zip(
                self.chains["chain_instance"], self.chains["chain_asym_id"], strict=True
            )
        )
        path.parent.mkdir(parents=True, exist_ok=True)
        save_cif_file(
            atoms,
            f"{self.entry_pdb_id}_{self.biounit_id}",
            path,
            source_block=next(iter(source.values())),
            source_asym_ids=source_asym_ids,
        )
        return path

    def contacts(
        self, *, cutoff: float = PROTEIN_NUCLEIC_ACID_CONTACT_CUTOFF
    ) -> pd.DataFrame:
        """Return residue-to-nucleotide contacts, including the assembly IDs."""
        rows = protein_nucleic_acid_contacts(
            self.atom_array,
            protein_chains=self.protein_chains,
            nucleic_acid_chains=self.nucleic_acid_chains,
            cutoff=cutoff,
        )
        return _with_assembly_ids(rows, self.entry_pdb_id, self.biounit_id)
