# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
from pathlib import Path
from shutil import copyfile

import pyarrow.parquet as pq

from plinder.data.pipeline import config, io, pipeline, tasks


def test_end_to_end(mock_alternative_datasets, monkeypatch, test_env, cif_2y4i):
    mock_alternative_datasets("2y4i")

    # Keep the download stage in the flow, but supply a small, fixed archive
    # instead of downloading a mutable whole PDB shard in an offline test.
    validation = cif_2y4i.parents[2] / "validation" / "2y4i_validation.xml.gz"
    sources = {"cif": (cif_2y4i, "pdb_00002y4i"), "val": (validation, "2y4i")}
    transfers = []

    def sync_fixture(*, kind: io.KIND_TYPES, two_char_code: str, data_dir: Path):
        assert two_char_code == "y4"
        source, entry_dir = sources[kind]
        target = data_dir / two_char_code / entry_dir / source.name
        target.parent.mkdir(parents=True, exist_ok=True)
        copyfile(source, target)
        transfers.append(kind)

    monkeypatch.setattr(io, "rsync_rcsb", sync_fixture)

    # refresh_bundled_ccd re-syncs biotite's bundled CCD from wwPDB via
    # setup_ccd (a heavy online download); the shipped bt_info snapshot is
    # already usable, so stub it out for the offline end-to-end run.
    monkeypatch.setattr(io, "refresh_bundled_ccd", lambda **kwargs: None)

    # make_ccd_ligand_dbs builds the ~50k-component CCD universe once per CCD
    # release, not per ingest; tests/data/test_ccd_ligand_dbs.py covers it.
    stages = ",".join(
        stage
        for stage in tasks.STAGES[: tasks.STAGES.index("collate_partitions")]
        if stage != "make_ccd_ligand_dbs"
    )
    import sys

    print(stages, file=sys.stderr, flush=True)
    conf = {
        "context": {
            "two_char_codes": "y4",
        },
        "flow": {
            "run_specific_stages": stages,
        },
        "scorer": {
            "sub_databases": "holo",
        },
    }
    cfg = config.get_config(config=conf)
    pipe = pipeline.IngestPipeline(conf=cfg)
    pipe.run()
    assert transfers == ["cif", "val"]
    table = pq.read_table(
        test_env / "index" / "annotation_table.parquet", columns=["entry_pdb_id"]
    )
    assert set(table["entry_pdb_id"].to_pylist()) == {"2y4i"}
