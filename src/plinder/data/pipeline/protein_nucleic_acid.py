# Copyright (c) 2026, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""Build and validate sharded protein–nucleic-acid release contacts."""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from collections.abc import Iterable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from plinder.core.index.protein_nucleic_acid import (
    _CONTACT_TYPES,
    PROTEIN_NUCLEIC_ACID_CONTACT_CUTOFF,
    _with_assembly_ids,
    protein_nucleic_acid_contacts,
)
from plinder.core.release import RELEASE_TABLES, PlinderRelease
from plinder.data.annotations.cif_utils import (
    build_biounit,
    get_mmcif_revision,
    read_mmcif_file,
)

CONTACT_SCHEMA = pa.schema(
    [
        ("entry_pdb_id", pa.string()),
        ("biounit_id", pa.string()),
        ("pna_id", pa.string()),
    ]
    + [(name, pa.type_for_alias(dtype)) for name, dtype in _CONTACT_TYPES.items()]
)
MANIFEST_SCHEMA = pa.schema(
    [
        ("shard", pa.string()),
        ("num_entries", pa.int64()),
        ("num_assemblies", pa.int64()),
        ("num_contacts", pa.int64()),
        ("contact_cutoff_angstrom", pa.float64()),
        ("input_sha256", pa.string()),
        (
            "source_minor_revision_overrides",
            pa.list_(
                pa.struct(
                    [
                        ("entry_pdb_id", pa.string()),
                        ("major", pa.int64()),
                        ("pinned_minor", pa.int64()),
                        ("actual_minor", pa.int64()),
                    ]
                )
            ),
        ),
    ]
)
_DIRECTORY = "protein_nucleic_acid_contacts"
_SHARD = "protein_nucleic_acid_contact_shard"
_MANIFEST = "protein_nucleic_acid_contact_manifest"


@dataclass(frozen=True)
class AssemblySpec:
    entry: str
    biounit_id: str
    protein: tuple[str, ...]
    nucleotide: tuple[str, ...]
    revision: tuple[int, int]


def contact_plan(
    data_dir: Path, *, shards: Iterable[str] | None = None
) -> dict[str, list[AssemblySpec]]:
    """Resolve mixed assemblies and source revisions for the requested shards."""
    requested = sorted(set(shards)) if shards is not None else None
    if requested == []:
        return {}
    # "empty" is the sentinel for an entirely empty export, so checking it
    # needs the global plan. Real shard filters run before the aggregation.
    restrict_shards = requested is not None and "empty" not in requested
    shard_filter = (
        "WHERE substr(b.entry_pdb_id, 2, 2) IN (SELECT unnest(?))"
        if restrict_shards
        else ""
    )
    release = PlinderRelease(data_dir)
    paths = [
        str(release.fetch(name))
        for name in ("entry_biounit_chains", "entry_chains", "entry_sources")
    ]
    with duckdb.connect(config={"threads": "2", "memory_limit": "1GB"}) as db:
        rows = db.execute(
            f"""WITH polymers AS (
                SELECT b.entry_pdb_id, b.biounit_id,
                    list(DISTINCT b.chain_instance ORDER BY b.chain_instance)
                        FILTER (WHERE c.chain_receptor_type='protein') AS protein,
                    list(DISTINCT b.chain_instance ORDER BY b.chain_instance)
                        FILTER (WHERE c.chain_receptor_type IN ('dna','rna','dna+rna')) AS nucleotide
                FROM read_parquet(?) b
                JOIN read_parquet(?) c USING(entry_pdb_id,chain_asym_id)
                {shard_filter}
                GROUP BY b.entry_pdb_id, b.biounit_id
            )
            SELECT p.entry_pdb_id, p.biounit_id, p.protein, p.nucleotide,
                   s.source_mmcif_major_revision, s.source_mmcif_minor_revision
            FROM polymers p LEFT JOIN read_parquet(?) s USING(entry_pdb_id)
            WHERE p.protein IS NOT NULL AND p.nucleotide IS NOT NULL
            ORDER BY p.entry_pdb_id, p.biounit_id""",
            [*paths[:2], requested, paths[2]] if restrict_shards else paths,
        ).fetchall()
    plan: defaultdict[str, list[AssemblySpec]] = defaultdict(list)
    seen: set[tuple[str, str]] = set()
    for entry, assembly, proteins, nucleotides, major, minor in rows:
        if major is None or minor is None:
            raise ValueError(f"Missing source revision for {entry}")
        if (entry, assembly) in seen:
            raise ValueError(
                f"Duplicate manifest entry for {entry} assembly {assembly}"
            )
        seen.add((entry, assembly))
        plan[entry[1:3]].append(
            AssemblySpec(
                entry,
                str(assembly),
                tuple(proteins),
                tuple(nucleotides),
                (major, minor),
            )
        )
    # Always publish a typed table, even for a release without mixed assemblies.
    result = dict(sorted(plan.items()))
    if not result and not restrict_shards:
        result["empty"] = []
    if requested is not None:
        return {shard: result[shard] for shard in requested if shard in result}
    return result


def _shard_metadata(specs: list[AssemblySpec]) -> dict[bytes, bytes]:
    inputs = json.dumps([asdict(spec) for spec in specs], sort_keys=True).encode()
    return {
        b"input_sha256": hashlib.sha256(inputs).hexdigest().encode(),
        b"contact_cutoff_angstrom": str(PROTEIN_NUCLEIC_ACID_CONTACT_CUTOFF).encode(),
    }


@contextmanager
def _atomic_path(path: Path) -> Iterator[Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent, prefix=".contact-build-") as tmp:
        pending = Path(tmp) / "pending.part"
        yield pending
        pending.replace(path)


def _write_shard(
    path: Path,
    cif_root: Path,
    specs: list[AssemblySpec],
    *,
    source_paths: Mapping[str, Path] | None = None,
    source_revision_overrides: Mapping[str, tuple[int, int]] | None = None,
) -> None:
    # The release pin is still part of the input fingerprint. An explicitly
    # selected minor substitution is recorded separately, never hidden by
    # rewriting the release index.
    pins = {spec.entry: spec.revision for spec in specs}
    overrides = _validate_revision_overrides(pins, source_revision_overrides or {})
    metadata = _shard_metadata(specs)
    if overrides:
        metadata[b"source_revision_overrides"] = json.dumps(
            overrides, sort_keys=True
        ).encode()
    schema = CONTACT_SCHEMA.with_metadata(metadata)
    key = list(RELEASE_TABLES[_DIRECTORY]["primary_key"])
    with _atomic_path(path) as pending:
        with pq.ParquetWriter(pending, schema, compression="zstd") as writer:
            for entry, entry_specs in groupby(specs, key=lambda spec: spec.entry):
                pdb = f"pdb_0000{entry}"
                source = (
                    source_paths[entry]
                    if source_paths is not None
                    else cif_root / entry[1:3] / pdb / f"{pdb}_xyz-enrich.cif.gz"
                )
                cif = read_mmcif_file(source)
                block = next(iter(cif.values()))
                entry_ids = (
                    block["entry"]["id"].as_array()
                    if "entry" in block and "id" in block["entry"]
                    else []
                )
                if (
                    len(entry_ids) != 1
                    or str(entry_ids[0]).strip().lower().removeprefix("pdb_0000")
                    != entry
                ):
                    raise ValueError(
                        f"{source}: expected mmCIF _entry.id {entry!r}, "
                        f"found {list(entry_ids)!r}"
                    )
                revision = get_mmcif_revision(block)
                for spec in entry_specs:
                    expected = overrides.get(entry, spec.revision)
                    if revision != expected:
                        raise ValueError(
                            f"{entry}: source revision {revision} != expected revision {expected}"
                        )
                    atoms = build_biounit(cif, spec.biounit_id)
                    missing = set(spec.protein + spec.nucleotide).difference(
                        np.unique(atoms.chain_id)
                    )
                    if missing:
                        raise ValueError(
                            f"{entry} assembly {spec.biounit_id}: missing chains {sorted(missing)}"
                        )
                    rows = _with_assembly_ids(
                        protein_nucleic_acid_contacts(
                            atoms,
                            protein_chains=spec.protein,
                            nucleic_acid_chains=spec.nucleotide,
                        ),
                        entry,
                        spec.biounit_id,
                    )
                    if rows.duplicated(subset=key).any():
                        raise ValueError(
                            f"{entry} assembly {spec.biounit_id}: duplicate contact keys"
                        )
                    if not rows.empty:
                        writer.write_table(
                            pa.Table.from_pandas(
                                rows, schema=schema, preserve_index=False
                            )
                        )


def _validate_revision_overrides(
    pins: Mapping[str, tuple[int, int]],
    overrides: Mapping[str, tuple[int, int]],
) -> dict[str, tuple[int, int]]:
    validated = {}
    for entry, revision in overrides.items():
        pin = pins.get(entry)
        if (
            pin is None
            or len(revision) != 2
            or any(type(number) is not int or number < 0 for number in revision)
            or revision[0] != pin[0]
            or revision[1] == pin[1]
        ):
            raise ValueError(
                f"{entry}: source override {revision} must differ only in the "
                f"minor revision of release pin {pin}"
            )
        validated[entry] = tuple(revision)
    return validated


def build_contact_shards(
    data_dir: Path, cif_root: Path, *, shards: Iterable[str] | None = None
) -> list[Path]:
    """Build selected shards from local NextGen sources; do not download anything."""
    if not cif_root.is_dir():
        raise NotADirectoryError(cif_root)
    release = PlinderRelease(data_dir)
    requested = sorted(set(shards)) if shards is not None else None
    plan = contact_plan(data_dir, shards=requested)
    unknown = set(requested or ()).difference(plan)
    if unknown:
        raise ValueError(f"No contact-plan shards named {sorted(unknown)}")
    paths = []
    for shard, specs in plan.items():
        path = release.path(_SHARD, shard=shard)
        _write_shard(path, cif_root, specs)
        paths.append(path)
    if requested is None:
        expected = set(paths)
        for obsolete in release.path(_DIRECTORY).glob("*.parquet"):
            if obsolete not in expected and (
                obsolete.is_file() or obsolete.is_symlink()
            ):
                obsolete.unlink()
    return paths


def _make_manifest(data_dir: Path) -> tuple[pa.Table, list[Path]]:
    release = PlinderRelease(data_dir)
    plan = contact_plan(data_dir)
    expected = {release.path(_SHARD, shard=shard) for shard in plan}
    actual = set(release.path(_DIRECTORY).glob("*.parquet"))
    if actual != expected:
        raise ValueError(
            "Protein–nucleic-acid contact shards do not match the release; "
            f"missing={sorted(p.stem for p in expected - actual)}, "
            f"unexpected={sorted(p.stem for p in actual - expected)}"
        )
    rows = []
    for shard, specs in plan.items():
        path = release.path(_SHARD, shard=shard)
        parquet = pq.ParquetFile(path)
        metadata = _shard_metadata(specs)
        if parquet.schema_arrow.remove_metadata() != CONTACT_SCHEMA or any(
            (parquet.schema_arrow.metadata or {}).get(k) != v
            for k, v in metadata.items()
        ):
            raise ValueError(
                f"Stale or incompatible protein–nucleic-acid contact shard: {path}"
            )
        pins = {spec.entry: spec.revision for spec in specs}
        overrides = _validate_revision_overrides(
            pins,
            json.loads(
                (parquet.schema_arrow.metadata or {}).get(
                    b"source_revision_overrides", b"{}"
                )
            ),
        )
        rows.append(
            {
                "shard": shard,
                "num_entries": len({spec.entry for spec in specs}),
                "num_assemblies": len(specs),
                "num_contacts": parquet.metadata.num_rows,
                "contact_cutoff_angstrom": PROTEIN_NUCLEIC_ACID_CONTACT_CUTOFF,
                "input_sha256": metadata[b"input_sha256"].decode(),
                "source_minor_revision_overrides": [
                    {
                        "entry_pdb_id": entry,
                        "major": actual[0],
                        "pinned_minor": pins[entry][1],
                        "actual_minor": actual[1],
                    }
                    for entry, actual in sorted(overrides.items())
                ],
            }
        )
    return pa.Table.from_pylist(rows, schema=MANIFEST_SCHEMA), sorted(expected)


def finalize_contact_shards(data_dir: Path) -> Path:
    """Validate all shards against the current release and write the public manifest."""
    manifest, _ = _make_manifest(data_dir)
    path = PlinderRelease(data_dir).path(_MANIFEST)
    with _atomic_path(path) as pending:
        pq.write_table(manifest, pending)
    return path


def validate_contact_artifacts(data_dir: Path, *, required: bool = False) -> list[Path]:
    """Return the exact public artifacts, rejecting partial or stale exports."""
    release = PlinderRelease(data_dir)
    manifest_path = release.path(_MANIFEST)
    if (
        not release.path(_DIRECTORY).exists()
        and not manifest_path.exists()
        and not required
    ):
        return []
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Run finalize for the missing contact manifest: {manifest_path}"
        )
    expected_manifest, shards = _make_manifest(data_dir)
    if not pq.read_table(manifest_path).equals(expected_manifest):
        raise ValueError("Stale protein–nucleic-acid contact manifest; rerun finalize")
    return [manifest_path, *shards]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    for name in ("list-shards", "build", "finalize"):
        cmd = subcommands.add_parser(name)
        cmd.add_argument(
            "working", type=Path, help="working release with collated index"
        )
        if name == "build":
            cmd.add_argument(
                "cif_root", type=Path, help="local NextGen mmCIF archive root"
            )
            cmd.add_argument(
                "--shard", action="append", help="shard to build; default: all"
            )
    args = parser.parse_args()
    if args.command == "list-shards":
        print("\n".join(contact_plan(args.working)))
    elif args.command == "build":
        for path in build_contact_shards(
            args.working, args.cif_root, shards=args.shard
        ):
            print(path)
    else:
        print(finalize_contact_shards(args.working))


if __name__ == "__main__":
    main()
