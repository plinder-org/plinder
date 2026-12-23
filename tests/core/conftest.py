"""Small on-disk contact files for reader and downloader tests."""

import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from plinder.core.release import PlinderRelease
from plinder.data.pipeline.protein_nucleic_acid import MANIFEST_SCHEMA


@pytest.fixture
def pna_cache(tmp_path):
    release = PlinderRelease(tmp_path)
    directory = release.path("protein_nucleic_acid_contacts")
    directory.mkdir(parents=True)
    manifest = release.path("protein_nucleic_acid_contact_manifest")
    entries = {"le": "2leb", "xy": "3xyz"}
    rows = {
        shard: {
            "shard": shard,
            "num_entries": 1,
            "num_assemblies": 1,
            "num_contacts": 1,
            "contact_cutoff_angstrom": 4.5,
            "input_sha256": digit * 64,
            "source_minor_revision_overrides": [
                {
                    "entry_pdb_id": entry,
                    "major": 1,
                    "pinned_minor": 0,
                    "actual_minor": 1,
                }
            ],
        }
        for (shard, entry), digit in zip(entries.items(), ("a", "b"), strict=True)
    }
    pq.write_table(
        pa.Table.from_pylist(list(rows.values()), schema=MANIFEST_SCHEMA), manifest
    )

    def write_shard(shard, *, stale=None):
        entry = entries[shard]
        row = rows[shard]
        metadata = {
            b"input_sha256": row["input_sha256"].encode(),
            b"contact_cutoff_angstrom": b"4.5",
            b"source_revision_overrides": json.dumps({entry: [1, 1]}).encode(),
        }
        if stale == "input":
            metadata[b"input_sha256"] = b"c" * 64
        if stale == "cutoff":
            metadata[b"contact_cutoff_angstrom"] = b"5.0"
        if stale == "revision":
            metadata[b"source_revision_overrides"] = b"{}"
        table = pa.table({"entry_pdb_id": [entry] * (2 if stale == "count" else 1)})
        pq.write_table(
            table.replace_schema_metadata(metadata), directory / f"{shard}.parquet"
        )

    return manifest, directory, write_shard
