# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""Read filtered similarity-score Parquet datasets."""

from __future__ import annotations

from collections.abc import Generator, Iterable
from numbers import Integral
from pathlib import Path
from typing import Any, TypeAlias

import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq

from plinder.core.release import PlinderRelease
from plinder.core.scores.store import (
    SCORE_KEYS,
    read_partitioned_scores,
    select_score_shards,
)

Filter: TypeAlias = tuple[str, str, Any]
Filters: TypeAlias = list[Filter] | list[list[Filter]] | None


def read_score_table(
    dataset: Path,
    *,
    columns: list[str] | None = None,
    filters: Filters = None,
) -> pd.DataFrame:
    """Read selected score rows without allowing an unbounded scan."""
    if not filters:
        raise ValueError("at least one score filter is required")
    return pd.read_parquet(dataset, columns=columns, filters=filters)


def query_score_table(
    artifact: str,
    *,
    release: PlinderRelease,
    columns: list[str] | None = None,
    filters: Filters = None,
) -> pd.DataFrame:
    """Route filtered reads before downloading, with legacy-release fallback."""
    if not filters or any(not branch for branch in filters):
        raise ValueError("at least one score filter is required")
    result = read_partitioned_scores(
        release, artifact, columns=columns, filters=filters
    )
    if result is not None:
        return result
    return read_score_table(release.fetch(artifact), columns=columns, filters=filters)


def iter_score_batches(
    artifact: str,
    *,
    release: PlinderRelease | None = None,
    columns: list[str] | None = None,
    filters: Filters = None,
    batch_size: int = 65_536,
    allow_full_scan: bool = False,
    use_threads: bool = True,
) -> Generator[pa.RecordBatch, None, None]:
    """Yield filtered scores as Arrow record batches without a full DataFrame.

    Supports the same projections, AND/OR filters, local releases, manifest
    routing and legacy Parquet fallback as the eager score-query functions.
    Each output batch contains at most ``batch_size`` rows. Scanner read-ahead
    is restricted; decoding buffers, dictionaries and filesystem metadata may
    use additional memory beyond one output batch. No complete score table is
    collected. On a release with a score-store manifest, score shards are
    fetched as needed; closing the iterator skips any remaining shards. Target
    lookup indexes may be fetched upfront. An older release without a manifest
    still needs to fetch the legacy artifact before scanning it.

    Unfiltered traversal requires ``allow_full_scan=True`` explicitly. An
    explicit ``release=PlinderRelease(data_dir=...)`` reads local files only.
    Input validation and file resolution occur when iteration starts.
    """
    if artifact not in SCORE_KEYS:
        raise ValueError(f"unsupported score artifact {artifact!r}")
    if (
        isinstance(batch_size, bool)
        or not isinstance(batch_size, Integral)
        or batch_size < 1
    ):
        raise ValueError("batch_size must be a positive integer")
    if filters and any(not branch for branch in filters):
        raise ValueError("empty score filter branches are not allowed")
    if not filters and not allow_full_scan:
        raise ValueError(
            "at least one score filter is required; set allow_full_scan=True to traverse all scores"
        )
    release = release or PlinderRelease()
    selection = select_score_shards(release, artifact, columns=columns, filters=filters)
    datasets: Iterable[ds.Dataset]
    if selection is None:
        datasets = (
            ds.dataset(release.fetch(artifact), format="parquet", partitioning="hive"),
        )
    else:
        datasets = selection.iter_datasets(release)
    expression = pq.filters_to_expression(filters) if filters else None
    for dataset in datasets:
        scanner = dataset.scanner(
            columns=columns,
            filter=expression,
            batch_size=int(batch_size),
            batch_readahead=0,
            fragment_readahead=1,
            use_threads=use_threads,
        )
        yield from scanner.to_batches()


__all__ = ["Filter", "Filters", "read_score_table", "iter_score_batches"]
