import json
from dataclasses import replace
from pathlib import Path
from shutil import copyfile

import pandas as pd
import pytest
from biotite.structure.io import pdbx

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
from plinder.data.pipeline.score_store import export_score_store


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


@pytest.fixture
def pna_inputs(tmp_path: Path) -> tuple[Path, Path, Path, pd.DataFrame]:
    working, cif_root = (tmp_path / x for x in ("working", "cifs"))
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
    return working, cif_root, src, metadata


def test_protein_nucleic_acid_contacts_build_publish_and_query(
    tmp_path: Path, pna_inputs: tuple[Path, Path, Path, pd.DataFrame]
) -> None:
    working, cif_root, _, metadata = pna_inputs
    public = tmp_path / "public"
    index = working / "index"
    major = int(metadata["source_mmcif_major_revision"].item())
    minor = int(metadata["source_mmcif_minor_revision"].item())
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


@pytest.mark.parametrize("minor_override", [False, True])
def test_pna_shard_rejects_wrong_deposited_entry(
    tmp_path: Path,
    pna_inputs: tuple[Path, Path, Path, pd.DataFrame],
    minor_override: bool,
) -> None:
    working, cif_root, source, _ = pna_inputs
    cif = read_mmcif_file(source)
    next(iter(cif.values()))["entry"]["id"] = pdbx.CIFColumn(["3XYZ"])
    wrong = tmp_path / "wrong.cif"
    cif.write(wrong)
    [spec] = contact_plan(working)["le"]
    overrides = None
    if minor_override:
        major, minor = spec.revision
        overrides = {spec.entry: spec.revision}
        spec = replace(spec, revision=(major, minor + 1))
    shard = working / "candidate.parquet"
    with pytest.raises(ValueError, match=r"_entry\.id '2leb'.*3XYZ"):
        _write_shard(
            shard,
            cif_root,
            [spec],
            source_paths={"2leb": wrong},
            source_revision_overrides=overrides,
        )
    assert not shard.exists()


def test_selective_pna_build_only_plans_requested_shards(
    pna_inputs: tuple[Path, Path, Path, pd.DataFrame],
) -> None:
    working, cif_root, _, _ = pna_inputs
    for table in ("entry_chains", "entry_biounit_chains"):
        path = working / "index" / f"{table}.parquet"
        data = pd.read_parquet(path)
        pd.concat([data, data.assign(entry_pdb_id="3xyz")]).to_parquet(path)
    # An unrelated mixed assembly lacking a pin must not break this task.
    with pytest.raises(ValueError, match="Missing source revision for 3xyz"):
        contact_plan(working)
    assert set(contact_plan(working, shards=["le"])) == {"le"}
    assert [
        path.stem for path in build_contact_shards(working, cif_root, shards=["le"])
    ] == ["le"]
    with pytest.raises(ValueError, match="No contact-plan shards.*zz"):
        build_contact_shards(working, cif_root, shards=["zz"])


def test_full_pna_build_retires_obsolete_shards(
    pna_inputs: tuple[Path, Path, Path, pd.DataFrame],
) -> None:
    working, cif_root, _, _ = pna_inputs
    [shard] = build_contact_shards(working, cif_root)
    stale = shard.with_name("zz.parquet")
    stale.touch()
    unrelated = shard.with_name("notes.txt")
    unrelated.touch()
    backup = shard.with_name("le-backup.parquet")
    backup.touch()

    build_contact_shards(working, cif_root, shards=["le"])
    assert stale.is_file()

    chains_path = working / "index" / "entry_chains.parquet"
    chains = pd.read_parquet(chains_path)
    chains.assign(chain_receptor_type="protein").to_parquet(chains_path)
    [empty] = build_contact_shards(working, cif_root)
    assert empty.stem == "empty"
    assert not shard.exists() and not stale.exists()
    assert backup.is_file()
    with pytest.raises(ValueError, match="unexpected=.*le-backup"):
        finalize_contact_shards(working)
    backup.unlink()
    assert pd.read_parquet(finalize_contact_shards(working))["shard"].tolist() == [
        "empty"
    ]

    chains.to_parquet(chains_path)
    assert build_contact_shards(working, cif_root) == [shard]
    assert not empty.exists()
    assert unrelated.is_file()
    assert pd.read_parquet(finalize_contact_shards(working))["shard"].tolist() == ["le"]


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


def _interface_scores(working: Path, score: int) -> None:
    pd.DataFrame(
        {
            "query_system": ["1abc__1"],
            "target_system": ["2def__1"],
            "similarity": [score],
        }
    ).to_parquet(working / RELEASE_PATHS["interface_similarity_scores"], index=False)


@pytest.mark.parametrize("legacy_manifest", [False, True])
def test_public_release_includes_only_completed_score_store_files(
    tmp_path: Path, legacy_manifest: bool
) -> None:
    working = tmp_path / "working"
    _working_release(working)
    _interface_scores(working, 91)
    manifest = export_score_store(working, working, "interface_similarity_scores")
    root = working / "score_store/interface_similarity_scores"
    if legacy_manifest:
        manifest.pop("source_signature")
        (root / "manifest.json").write_text(json.dumps(manifest))
    (root / "unlisted.parquet").write_bytes(b"private work")
    public = tmp_path / "public"
    prepare_public_release(working, public)
    assert (public / root.relative_to(working) / "manifest.json").is_file()
    for group in ("data", "targets"):
        for files in manifest[group].values():
            assert all(
                (public / root.relative_to(working) / name).is_file() for name in files
            )
    assert not (public / root.relative_to(working) / "unlisted.parquet").exists()


def test_public_release_rejects_stale_score_store_with_unchanged_row_count(
    tmp_path: Path,
) -> None:
    working = tmp_path / "working"
    public = tmp_path / "public"
    _working_release(working)
    _interface_scores(working, 91)
    export_score_store(working, working, "interface_similarity_scores")
    prepare_public_release(working, public, copy=True)

    _interface_scores(working, 80)
    with pytest.raises(
        ValueError, match="stale score store.*interface_similarity_scores"
    ):
        prepare_public_release(working, public, replace=True, copy=True)

    assert pd.read_parquet(public / RELEASE_PATHS["interface_similarity_scores"])[
        "similarity"
    ].tolist() == [91]


def test_public_release_rejects_score_store_traversal(tmp_path: Path) -> None:
    working = tmp_path / "working"
    _working_release(working)
    root = working / "score_store/interface_similarity_scores"
    root.mkdir(parents=True)
    (root / "manifest.json").write_text(
        json.dumps(
            {
                "version": 1,
                "artifact": "interface_similarity_scores",
                "data": {"ab": ["../../private.parquet"]},
                "targets": {},
            }
        )
    )
    with pytest.raises(ValueError, match="unsafe"):
        prepare_public_release(working, tmp_path / "public")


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
