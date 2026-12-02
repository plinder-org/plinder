# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from plinder.core.index import utils


def mock_path(*, rel: str = "", download: bool = False, force_progress: bool = False):
    obj = Path(
        "/".join(
            [
                str(os.getenv("PLINDER_MOUNT")),
                str(os.getenv("PLINDER_BUCKET")),
                str(os.getenv("PLINDER_RELEASE")),
            ]
        )
    )
    return obj / rel if rel else obj


@pytest.fixture
def mock_cpl(read_plinder_mount, monkeypatch):
    monkeypatch.setattr(
        "plinder.core.utils.cpl.get_plinder_path",
        mock_path,
    )
    monkeypatch.setattr(
        "plinder.core.utils.cpl.download_paths",
        lambda **kws: None,
    )
    yield

    from plinder.core.utils import config

    config._config._clear()


@pytest.mark.parametrize(
    "args",
    [
        [],
        ["--release", "2024-04"],
        ["--release-number", "2"],
        ["--release", "2026-07", "--release-number", "2"],
    ],
)
def test_download_cmd(args, mock_cpl):
    utils.download_plinder_cmd(args=args + ["-y"])


def test_download_cmd_forwards_release_identity(mock_cpl, monkeypatch):
    calls = []
    original_get_config = utils.get_config

    def track_config(**kwargs):
        calls.append(kwargs.get("config"))
        return original_get_config(**kwargs)

    monkeypatch.setattr(utils, "get_config", track_config)

    utils.download_plinder_cmd(
        args=["--release", "2026-07", "--release-number", "2", "-y"]
    )

    assert calls == [
        {
            "data": {
                "plinder_release": "2026-07",
                "plinder_release_number": "2",
            }
        }
    ]


def test_download_cmd_does_not_fetch_source_mmcif_cache(mock_cpl, monkeypatch):
    from plinder.core.utils import cpl

    requested = []

    def track_path(**kwargs):
        requested.append(kwargs.get("rel", ""))
        return mock_path(**kwargs)

    monkeypatch.setattr(cpl, "get_plinder_path", track_path)

    utils.download_plinder_cmd(args=["-y"])

    assert "index/annotation_table.parquet" in requested
    assert "index/linked_apo_structures.parquet" in requested
    assert "index/interface_apo_structures.parquet" in requested
    assert not any(path.startswith("source_mmcifs") for path in requested)


def test_default_download_includes_covers_but_not_complete_scores(
    mock_cpl, monkeypatch
):
    from plinder.core.utils import cpl

    requested = []

    def track_path(**kwargs):
        requested.append(kwargs.get("rel", ""))
        return mock_path(**kwargs)

    monkeypatch.setattr(cpl, "get_plinder_path", track_path)
    monkeypatch.setattr("builtins.input", lambda prompt: "n")

    utils.download_plinder_cmd(args=[])

    assert "ligand_sampling" in requested
    assert "interface_sampling" in requested
    assert "index/ligand_clusters.parquet" in requested
    assert "index/interface_clusters.parquet" in requested
    assert "protein_clusters/sequence.parquet" in requested
    assert "protein_clusters/structure.parquet" in requested
    assert "exports/ligand_similarity_scores.parquet" not in requested
    assert "exports/interface_similarity_scores.parquet" not in requested
    assert "exports/interface_half_similarity_scores.parquet" not in requested
    assert "ligand_clusters" not in requested
    assert "interface_clusters" not in requested


def test_download_uses_only_release_artifacts(mock_cpl, monkeypatch):
    from plinder.core.utils import cpl

    requested = []

    def track_path(**kwargs):
        requested.append(kwargs.get("rel", ""))
        return mock_path(**kwargs)

    monkeypatch.setattr(cpl, "get_plinder_path", track_path)

    utils.download_plinder_cmd(args=["-y"])

    assert "alignment_cigars" in requested
    assert "search_databases" in requested
    assert not any(path == "scores" or path.startswith("scores/") for path in requested)
    assert "entries" not in requested
    assert "systems" not in requested
    assert "links" not in requested
    assert "linked_structures" not in requested
    assert set(requested) <= {
        path for path in utils.RELEASE_PATHS.values() if "{" not in path
    }


def test_download_can_skip_large_artifact_groups(mock_cpl, monkeypatch):
    from plinder.core.utils import cpl

    requested = []

    def track_path(**kwargs):
        requested.append(kwargs.get("rel", ""))
        return mock_path(**kwargs)

    monkeypatch.setattr(cpl, "get_plinder_path", track_path)
    monkeypatch.setattr("builtins.input", lambda prompt: "n")

    utils.download_plinder_cmd(args=[])

    large_paths = {
        utils.RELEASE_PATHS[artifact_name]
        for _, artifact_names, large_download in utils._DOWNLOAD_GROUPS
        if large_download
        for artifact_name in artifact_names
    }
    assert requested
    assert large_paths.isdisjoint(requested)


def test_bulk_download_supports_releases_without_score_store(mock_cpl, monkeypatch):
    def track_path(**kwargs):
        if kwargs["rel"] == "score_store":
            raise FileNotFoundError("not repackaged yet")
        return mock_path(**kwargs)

    monkeypatch.setattr(utils.cpl, "get_plinder_path", track_path)
    utils.download_plinder_cmd(args=["-y"])


@pytest.mark.parametrize(
    "export", ["absent", "partial", "stale", "complete", "offline"]
)
def test_bulk_pna_download_requires_manifest_shards(
    tmp_path, monkeypatch, export, pna_cache
):
    import plinder.core.release as release_module
    from plinder.core.utils import cpl

    monkeypatch.setenv("PLINDER_OFFLINE", "true" if export == "offline" else "false")
    monkeypatch.delenv("PLINDER_OFFLINE_MODE", raising=False)
    config = SimpleNamespace(
        data=SimpleNamespace(plinder_dir=tmp_path, plinder_remote="https://example.org")
    )
    monkeypatch.setattr(utils, "get_config", lambda **kwargs: config)
    monkeypatch.setattr(release_module, "get_config", lambda: config)
    manifest_name = "protein_nucleic_acid_contact_manifest"
    manifest_rel = utils.RELEASE_PATHS[manifest_name]
    monkeypatch.setattr(utils, "_DOWNLOAD_GROUPS", (("PNA", (manifest_name,), True),))
    manifest, directory, write_shard = pna_cache
    retired = directory / "zz.parquet"
    retired.touch()
    backup = directory / "le-backup.parquet"
    backup.touch()
    if export == "absent":
        manifest.unlink()
    elif export == "offline":
        write_shard("le")
        write_shard("xy")

    requested = []

    def get_path(*, rel):
        assert rel == manifest_rel
        requested.append(rel)
        return manifest

    def download_paths(*, paths, force_progress):
        assert force_progress
        requested.extend(path.name for path in paths)
        for path in paths:
            if export == "offline" or (
                export == "partial" and path.name == "xy.parquet"
            ):
                continue
            stale = "input" if export == "stale" and path.stem == "xy" else None
            write_shard(path.stem, stale=stale)

    monkeypatch.setattr(cpl, "get_plinder_path", get_path)
    monkeypatch.setattr(cpl, "download_paths", download_paths)
    if export == "partial":
        with pytest.raises(FileNotFoundError, match=r"Incomplete.*xy\.parquet"):
            utils.download_plinder_cmd(["--yes"])
    elif export == "stale":
        with pytest.raises(ValueError, match=r"Stale PNA contact shard .*xy.parquet"):
            utils.download_plinder_cmd(["--yes"])
    else:
        utils.download_plinder_cmd(["--yes"])
    assert requested == (
        [manifest_rel]
        if export == "absent"
        else [manifest_rel, "le.parquet", "xy.parquet"]
    )
    assert backup.is_file()
    assert retired.is_file() == (export != "complete")
