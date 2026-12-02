# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""Streaming must match eager queries, keep routing, and never collect scores."""

import shutil

import pandas as pd
import pyarrow as pa
import pytest

from plinder.core import PlinderRelease
from plinder.core.scores import (
    iter_interface_similarity,
    iter_ligand_similarity,
    iter_score_batches,
)
from plinder.core.scores.query import query_score_table
from plinder.core.scores.store import score_bucket
from plinder.data.pipeline.score_store import export_score_store


@pytest.fixture(scope="module")
def scores(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("streaming")
    root = tmp_path / "source"
    path = root / "exports/interface_similarity_scores.parquet"
    path.parent.mkdir(parents=True)
    frame = pd.DataFrame(
        {
            "query_system": ["1abc__1", "2def__1", "3ghi__1", "1abc__1", "4jkl__1"],
            "target_system": ["2def__1", "1abc__1", "2def__1", "2def__1", "1abc__1"],
            "similarity": pd.Series([91, 32, 73, 91, 50], dtype="int8"),
        }
    )
    frame.to_parquet(path, index=False, row_group_size=2)
    stored = tmp_path / "stored"
    manifest = export_score_store(root, stored, "interface_similarity_scores")
    return root, stored, frame, manifest


def canonical(frame):
    return frame.sort_values(list(frame.columns)).reset_index(drop=True)


@pytest.mark.parametrize("stored", [False, True])
@pytest.mark.parametrize(
    "filters",
    [
        [("similarity", ">", 50)],
        [("query_system", "==", "1abc__1")],
        [("target_system", "==", "1abc__1")],
        [[("query_system", "==", "1abc__1")], [("similarity", "<", 50)]],
        [("query_system", "in", ["1abc__1", "3ghi__1"])],
        [("query_system", "==", "absent")],
    ],
)
@pytest.mark.parametrize("columns", [None, ["similarity"]])
def test_stream_matches_eager(scores, stored, filters, columns):
    source, optimized, _, _ = scores
    release = PlinderRelease(optimized if stored else source)
    expected = query_score_table(
        "interface_similarity_scores", release=release, columns=columns, filters=filters
    )
    batches = list(
        iter_interface_similarity(
            release=release, columns=columns, filters=filters, batch_size=2
        )
    )
    assert all(isinstance(b, pa.RecordBatch) and b.num_rows <= 2 for b in batches)
    actual = (
        pa.Table.from_batches(batches).to_pandas() if batches else expected.iloc[:0]
    )
    pd.testing.assert_frame_equal(canonical(actual), canonical(expected))


@pytest.mark.parametrize("stored", [False, True])
def test_full_scan_is_explicit_and_does_not_collect(scores, stored, monkeypatch):
    source, optimized, frame, _ = scores
    release = PlinderRelease(optimized if stored else source)
    expected = query_score_table(
        "interface_similarity_scores",
        release=release,
        filters=[("similarity", ">=", 0)],
    )
    monkeypatch.setattr(
        pd, "read_parquet", lambda *a, **k: pytest.fail("collected DataFrame")
    )
    with pytest.raises(ValueError, match="filter"):
        next(iter_interface_similarity(release=release))
    batches = list(
        iter_interface_similarity(release=release, allow_full_scan=True, batch_size=1)
    )
    actual = pa.Table.from_batches(batches).to_pandas()
    pd.testing.assert_frame_equal(canonical(actual), canonical(expected))


def test_routing_and_failure_are_preserved(scores, monkeypatch, tmp_path):
    import plinder.core.scores.store as store

    _, optimized, _, manifest = scores
    copied = tmp_path / "copy"
    shutil.copytree(optimized, copied)
    optimized = copied
    opened = []
    original = store._file

    def record(root, relative, release):
        opened.append(relative)
        return original(root, relative, release)

    monkeypatch.setattr(store, "_file", record)
    list(
        iter_interface_similarity(
            release=PlinderRelease(optimized),
            filters=[("query_system", "==", "1abc__1")],
        )
    )
    assert opened == manifest["data"][score_bucket("1abc__1")]
    (optimized / "score_store/interface_similarity_scores" / opened[0]).unlink()
    with pytest.raises(FileNotFoundError, match="score-store"):
        next(
            iter_interface_similarity(
                release=PlinderRelease(optimized),
                filters=[("query_system", "==", "1abc__1")],
            )
        )


def test_downloads_stop_when_iteration_stops(scores, monkeypatch):
    from plinder.core.scores import store

    _, optimized, _, manifest = scores
    artifact = "interface_similarity_scores"
    root = optimized / "score_store" / artifact
    selected = [
        root / path
        for bucket in sorted(manifest["data"])
        for path in manifest["data"][bucket]
    ]
    assert len(selected) > 1
    downloads = []

    def fetch(_release, name, **params):
        assert name == "score_store_manifest"
        assert params == {"artifact": artifact}
        return root / "manifest.json"

    def record(*, paths):
        downloads.extend(paths)

    monkeypatch.setattr(PlinderRelease, "fetch", fetch)
    monkeypatch.setattr(store.cpl, "download_paths", record)
    iterator = iter_interface_similarity(allow_full_scan=True, batch_size=1)
    assert not downloads
    assert next(iterator).num_rows == 1
    iterator.close()
    assert downloads == selected[:1]


@pytest.mark.parametrize("size", [0, -1, True, 1.5])
def test_invalid_size_before_fetch(size, monkeypatch):
    monkeypatch.setattr(PlinderRelease, "fetch", lambda *a, **k: pytest.fail("fetch"))
    with pytest.raises(ValueError, match="batch_size"):
        next(
            iter_score_batches(
                "ligand_similarity_scores", batch_size=size, allow_full_scan=True
            )
        )


def test_empty_selection_still_validates_columns(scores):
    with pytest.raises(pa.ArrowInvalid):
        next(
            iter_interface_similarity(
                release=PlinderRelease(scores[1]),
                columns=["bad_column"],
                filters=[("query_system", "==", "absent")],
            )
        )


def test_ligand_wrapper_and_early_close(tmp_path):
    path = tmp_path / "exports/ligand_similarity_scores.parquet"
    path.parent.mkdir()
    pd.DataFrame(
        {
            "query_ligand_id": ["a", "b", "c"],
            "target_ligand_id": ["b", "a", "a"],
            "pocket_qcov": [85, 60, 45],
        }
    ).to_parquet(path, index=False)
    iterator = iter_ligand_similarity(
        release=PlinderRelease(tmp_path), allow_full_scan=True, batch_size=1
    )
    first = next(iterator)
    assert first.num_rows == 1
    iterator.close()
    with pytest.raises(StopIteration):
        next(iterator)
