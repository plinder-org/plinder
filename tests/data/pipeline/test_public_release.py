from pathlib import Path
from shutil import copyfile

import pandas as pd
import pytest

from plinder.core import query_protein_nucleic_acid_contacts, query_table
from plinder.core.release import RELEASE_PATHS, PlinderRelease
from plinder.data.annotations.cif_utils import get_mmcif_revision, read_mmcif_file
from plinder.data.pipeline.protein_nucleic_acid import (
    _write_shard,
    build_contact_shards,
    contact_plan,
    finalize_contact_shards,
)
from plinder.data.pipeline.public_release import (
    _FILE_ARTIFACTS,
    _PARQUET_DIRECTORIES,
    _SAMPLING_DIRECTORIES,
    _SEARCH_DATABASES,
    prepare_public_release,
)


def _working_release(root: Path) -> None:
    for name in _FILE_ARTIFACTS:
        path = root / RELEASE_PATHS[name]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"table")
    for name in _PARQUET_DIRECTORIES:
        path = root / RELEASE_PATHS.get(name, name) / "part.parquet"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"scores")
        (path.parent / "local.json").write_text("/scicore/private/path")
    for name in _SAMPLING_DIRECTORIES:
        directory = root / RELEASE_PATHS.get(name, name)
        cover = directory / "directed_set_cover/metric=pocket_qcov/threshold=50.parquet"
        cover.parent.mkdir(parents=True, exist_ok=True)
        cover.write_bytes(b"cover")
        cache = directory / "directed_set_cover/reductions/part.parquet"
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_bytes(b"cache")
    for name in _SEARCH_DATABASES:
        folder = root / "search_databases" / name
        folder.mkdir(parents=True)
        (folder / "db").write_bytes(b"database")
        (folder / "alias").symlink_to("db")
        (folder / "local.json").write_text("/scicore/private/path")
    (root / "search_databases" / "holo_steam").mkdir()
    (root / "search_databases" / "holo_steam" / "db").write_bytes(b"tea")
    (root / "scores").mkdir()
    (root / "scores" / "temporary.parquet").write_bytes(b"work")


def test_public_release_contains_only_reader_artifacts(tmp_path: Path) -> None:
    working = tmp_path / "working"
    public = tmp_path / "public"
    _working_release(working)

    count = prepare_public_release(working, public)

    assert count > len(_FILE_ARTIFACTS)
    assert (public / RELEASE_PATHS["annotation_table"]).read_bytes() == b"table"
    assert (public / "search_databases/holo_foldseek/alias").read_bytes() == b"database"
    assert (public / "search_databases/holo_foldseek/alias").is_symlink()
    assert (public / "search_databases/holo_foldseek/db").stat().st_ino == (
        working / "search_databases/holo_foldseek/db"
    ).stat().st_ino
    assert not list(public.rglob("*.json"))
    assert not (public / "search_databases/holo_steam").exists()
    assert not (public / "scores").exists()
    for name in _SAMPLING_DIRECTORIES:
        directory = public / RELEASE_PATHS.get(name, name)
        assert (
            directory / "directed_set_cover/metric=pocket_qcov/threshold=50.parquet"
        ).read_bytes() == b"cover"
        assert not (directory / "directed_set_cover/reductions").exists()


def test_protein_nucleic_acid_contacts_build_publish_and_query(tmp_path: Path) -> None:
    working, public, cif_root = (tmp_path / x for x in ("working", "public", "cifs"))
    _working_release(working)
    index = working / "index"
    fixture = (
        Path(__file__).resolve().parents[2]
        / "test_data/xx/pdb_00002leb/pdb_00002leb_xyz-enrich.cif.gz"
    )
    src = cif_root / "le/pdb_00002leb" / fixture.name
    src.parent.mkdir(parents=True)
    copyfile(fixture, src)
    major, minor = get_mmcif_revision(next(iter(read_mmcif_file(src).values())))
    metadata = pd.DataFrame(
        {
            "entry_pdb_id": ["2leb"],
            "source_mmcif_major_revision": [major],
            "source_mmcif_minor_revision": [minor],
        }
    )
    metadata.to_parquet(index / "entry_sources.parquet")
    pd.DataFrame(
        {
            "entry_pdb_id": ["2leb", "2leb"],
            "chain_asym_id": ["A", "B"],
            "chain_receptor_type": ["protein", "rna"],
        }
    ).to_parquet(index / "entry_chains.parquet")
    pd.DataFrame(
        {
            "entry_pdb_id": ["2leb", "2leb"],
            "biounit_id": ["1", "1"],
            "chain_instance": ["1.A", "1.B"],
            "chain_asym_id": ["A", "B"],
        }
    ).to_parquet(index / "entry_biounit_chains.parquet")

    assert list(contact_plan(working)) == ["le"]
    with pytest.raises(ValueError, match="missing=.*le"):
        finalize_contact_shards(working)
    [shard] = build_contact_shards(working, cif_root, shards=["le"])
    with pytest.raises(FileNotFoundError, match="finalize"):
        prepare_public_release(working, public)
    manifest = finalize_contact_shards(working)
    prepare_public_release(working, public, require_protein_na_contacts=True)
    assert (public / shard.relative_to(working)).is_file()
    assert (public / manifest.relative_to(working)).is_file()
    assert not (public / "source_mmcifs").exists()
    release = PlinderRelease(public)
    contacts = query_protein_nucleic_acid_contacts(["2LEB"], release=release)
    assert not contacts.empty
    assert contacts["pna_id"].unique().tolist() == ["pna:2leb__1__1.B"]
    assert contacts["base_distance"].notna().any()
    assert contacts["backbone_distance"].notna().any()
    assert query_protein_nucleic_acid_contacts("3lec", release=release).empty
    assert query_protein_nucleic_acid_contacts("3abc", release=release).empty
    generic = query_table(
        "protein_nucleic_acid_contacts",
        filters=[("entry_pdb_id", "==", "2leb")],
        release=release,
    )
    assert (
        len(contacts)
        == len(generic)
        == pd.read_parquet(manifest)["num_contacts"].item()
    )

    # Atomic replacement of a working index mirrors how repaired tables are installed.
    metadata["source_mmcif_minor_revision"] += 1
    new_index = index / "new_sources.parquet"
    metadata.to_parquet(new_index)
    new_index.replace(index / "entry_sources.parquet")
    with pytest.raises(ValueError, match="Stale or incompatible"):
        prepare_public_release(working, public, replace=True)
    with pytest.raises(ValueError, match="source revision"):
        build_contact_shards(working, cif_root, shards=["le"])
    assert len(pd.read_parquet(shard)) == len(contacts)

    # An explicit minor-only substitution is reported; majors remain pinned.
    plan = contact_plan(working)
    with pytest.raises(ValueError, match="must differ only in the minor"):
        _write_shard(
            shard,
            cif_root,
            plan["le"],
            source_revision_overrides={"2leb": (major + 1, minor)},
        )
    _write_shard(
        shard, cif_root, plan["le"], source_revision_overrides={"2leb": (major, minor)}
    )
    manifest = finalize_contact_shards(working)
    prepare_public_release(
        working, public, replace=True, require_protein_na_contacts=True
    )
    assert pd.read_parquet(manifest)["source_minor_revision_overrides"].iloc[
        0
    ].tolist() == [
        {
            "entry_pdb_id": "2leb",
            "major": major,
            "pinned_minor": minor + 1,
            "actual_minor": minor,
        }
    ]


def test_public_release_allows_an_empty_monomer_universe(tmp_path: Path) -> None:
    working = tmp_path / "working"
    _working_release(working)
    for name in ("monomer_mmseqs", "monomer_foldseek"):
        for path in sorted((working / "search_databases" / name).iterdir()):
            path.unlink()
        (working / "search_databases" / name).rmdir()
    monomer_scores = working / RELEASE_PATHS["monomer_similarity_scores"]
    for path in monomer_scores.iterdir():
        path.unlink()
    monomer_scores.rmdir()

    prepare_public_release(working, tmp_path / "public")

    assert (tmp_path / "public/search_databases/holo_mmseqs/db").is_file()
    assert not (tmp_path / "public/search_databases/monomer_mmseqs").exists()


def test_public_release_replacement_drops_old_files(tmp_path: Path) -> None:
    working = tmp_path / "working"
    public = tmp_path / "public"
    _working_release(working)
    prepare_public_release(working, public)
    (public / "stale.parquet").write_bytes(b"old")

    with pytest.raises(FileExistsError):
        prepare_public_release(working, public)
    prepare_public_release(working, public, replace=True, copy=True)

    assert not (public / "stale.parquet").exists()
    assert (public / "search_databases/holo_foldseek/db").stat().st_ino != (
        working / "search_databases/holo_foldseek/db"
    ).stat().st_ino


def test_missing_public_file_does_not_replace_release(tmp_path: Path) -> None:
    working = tmp_path / "working"
    public = tmp_path / "public"
    _working_release(working)
    prepare_public_release(working, public)
    (working / RELEASE_PATHS["annotation_table"]).unlink()

    with pytest.raises(FileNotFoundError, match="annotation_table.parquet"):
        prepare_public_release(working, public, replace=True)

    assert (public / RELEASE_PATHS["annotation_table"]).is_file()


def test_public_release_rejects_external_database_links(tmp_path: Path) -> None:
    working = tmp_path / "working"
    public = tmp_path / "public"
    _working_release(working)
    alias = working / "search_databases/holo_foldseek/alias"
    alias.unlink()
    alias.symlink_to("../../scores/temporary.parquet")

    with pytest.raises(ValueError, match="link leaves the public release"):
        prepare_public_release(working, public)

    assert not public.exists()


def test_public_release_rejects_absolute_internal_database_links(
    tmp_path: Path,
) -> None:
    working = tmp_path / "working"
    public = tmp_path / "public"
    _working_release(working)
    alias = working / "search_databases/holo_foldseek/alias"
    alias.unlink()
    alias.symlink_to(working / "search_databases/holo_foldseek/db")

    with pytest.raises(ValueError, match="absolute link"):
        prepare_public_release(working, public, copy=True)

    assert not public.exists()
