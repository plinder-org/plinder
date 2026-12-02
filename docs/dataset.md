---
sd_hide_title: true
---

# Dataset

PLINDER, the **Protein & Ligand INteraction Dataset and Evaluation Resource**,
extracts protein-ligand systems and protein-protein interfaces from the PDB.

## Release layout

PLINDER releases are identified by the month of their PDB snapshot
(`YYYY-MM`; the current release is `2026-09`) and served from
`https://cameo3d.org/plinder/PLINDER-<release-month>/`. The file layout is:

:::{note}
Historical releases remain available at `gs://plinder/2024-04/v0`,
`gs://plinder/2024-04/v1`, and `gs://plinder/2024-06/v2`. Their layout and APIs
differ from the current release.
:::

```text
PLINDER-<release-month>/
├── index/
│   ├── annotation_table.parquet
│   ├── system_validation.parquet
│   ├── entry_chains.parquet
│   ├── entry_biounit_chains.parquet
│   ├── entry_metadata.parquet
│   ├── entry_sources.parquet
│   ├── interface_annotation_table.parquet
│   ├── alignment_chain_lookup.parquet
│   ├── linked_apo_structures.parquet
│   ├── interface_apo_structures.parquet
│   ├── ligand_pocket_membership.parquet
│   ├── ligand_pocket_residues.parquet
│   ├── protein_nucleic_acid_contacts/       # optional, one Parquet file per PDB shard
│   ├── protein_nucleic_acid_contact_shards.parquet
│   ├── ligand_pocket_representatives.parquet
│   ├── ligand_clusters.parquet
│   ├── ligand_affinity.parquet
│   ├── bindingdb_measurements.parquet
│   ├── ligand_mmp_pairs.parquet
│   ├── interface_half_representatives.parquet
│   ├── interface_membership.parquet
│   ├── interface_representatives.parquet
│   └── interface_clusters.parquet
├── protein_clusters/
│   ├── sequence.parquet
│   └── structure.parquet
├── ligand_archives/
│   └── {two_char_code}.parquet
├── alignment_cigars/
│   └── search_db={holo,apo,interface_apo}/
│       └── alignment_type={foldseek,mmseqs}/
│           └── shard={two_char_code}.parquet
├── ligand_scores/
│   └── retained.parquet
├── ligand_sampling/
│   ├── set_cover/metric={metric}/threshold={threshold}.parquet
│   └── directed_set_cover/metric={metric}/threshold={threshold}.parquet
├── interface_sampling/
│   └── directed_set_cover/metric={interface_qcov,interface_side_qcov}/threshold={threshold}.parquet
├── search_databases/
│   ├── holo_foldseek/
│   ├── holo_mmseqs/
│   ├── monomer_foldseek/
│   └── monomer_mmseqs/
└── exports/
    ├── ligand_similarity_scores.parquet
    ├── interface_similarity_scores.parquet
    ├── interface_half_similarity_scores.parquet
    ├── protein_similarity_scores/
    │   └── alignment_type={foldseek,mmseqs}/
    │       └── shard={two_char_code}.parquet
    └── monomer_similarity_scores/
        └── alignment_type={foldseek,mmseqs}/
            └── monomer_{holo,monomer}_{batch}.parquet
```

`plinder_download` downloads the index and representative-cover tables by
default. It asks before downloading ligand archives, alignments, score files,
complete similarity tables, and search databases; `--yes` downloads every
group. APIs fetch missing optional files when they need them unless offline
mode is enabled. Source PDB mmCIFs are separate: they are fetched per PDB entry
during reconstruction and are not part of the bulk download.

### Selective score downloads

Releases with a `score_store/<artifact>/manifest.json` support downloading
only the score shards needed by a query. The score-query APIs and columns
are unchanged. For example, filter on `query_ligand_id`, `query_system`,
`query_half_interface_id`, or `query_entry` using `==` or `in` to select
query shards. Chemical ligand scores use numeric ligand-ID ranges.
Row order is not guaranteed; sort the result explicitly when order matters.

Target-only equality and membership queries use an exact target-to-shard
index. Scores remain directed: a target lookup does not substitute the
reverse pair's score. Queries with only a score threshold, or many widely
distributed IDs, can still need most of the release. Column projection
reduces local reads, but whole selected shard files are downloaded.

The client checks for this manifest before fetching score data. Until the
new exports are published, it reads the existing release layout, which
can require a large first download. A missing shard in a manifest-backed
release is an error, not a reason to silently download a legacy table.
Offline use requires the manifest and every shard needed by the query.

Release maintainers can repackage finalized scores without recomputing
them or changing the source files:

```bash
python -m plinder.data.pipeline.score_store WORKING_RELEASE STAGING_RELEASE \
    --threads 2 --memory-limit 2GB
```

Run this release-wide operation on a compute node with adequate temporary
disk space. It writes only `STAGING_RELEASE/score_store/`, refuses to
overwrite an existing artifact, and installs each artifact atomically.
The memory limit controls the engine's working-memory budget, not total
process RAM; allow additional headroom and disk space for external sorts.
Each query bucket is sorted in a fresh engine session. Target-routing
indices are deduplicated per query bucket and finalized in eight groups,
without a release-wide in-memory sort or deduplication.
Exports retain all rows (including duplicate rows), original columns and
types, and directionality. Each bucket is sorted and checked using row
counts and order-independent row fingerprints. The manifest records the
total row count, schema, fingerprint, and all data/index file paths.

For deployment, place the completed `score_store/` beside the other finalized
artifacts in a separate working release tree, then run
`plinder_prepare_release` as usual. The public-release allowlist includes
only completed, manifest-listed score-store files. Keep the existing score
artifacts for older clients. Publishing the new files is a separate step;
running the exporter never uploads anything.

(annotation-table-target)=
(annotation-tables-index)=

## Release tables

The following are all registered release tables available through
`query_table()`. The main tables of interest are `annotation`, which has one
row per ligand, and `interface_annotations`, which has one row per
protein-protein interface. The remaining tables separate entry,
chain, validation, cluster, and representative data so clients only load it
when needed. `query_table()` can request columns across related tables in a
single query and selects the required relationships from those columns.

- `annotation`: ligand annotations and reconstructable system IDs, including
  `ligand_validation_*` for that ligand's own residues (all members of a
  multi-chain covalent ligand) and `ligand_pocket_validation_*` for its own
  neighboring receptor residues;
- `system_validation`: ligand and pocket validation summaries for each
  system;
- `entry_chains`: one polymer chain in a PDB entry, including
  `chain_unresolved_fraction` (unresolved residues / SEQRES length, from 0 to 1);
- `entry_biounit_chains`: one chain instance in a biological assembly;
- `protein_nucleic_acid_contacts`: one residue–nucleotide contact in a
  biological assembly, where the release includes this optional export;
- `entry_metadata`: experimental and entry-validation metadata;
- `entry_sources`: the source mmCIF revision used for the release;
- `interface_annotations`: one protein-chain interface;
- `alignment_chain_lookup`: protein-chain search identifiers and
  residue mappings;
- `linked_apo_structures`: ranked apo chains linked to holo ligands;
- `interface_apo_structures`: ranked apo chains linked to each side of a
  protein interface;
- `ligand_pocket_membership`: ligand-to-pocket-representative
  assignments;
- `ligand_pocket_representatives`: the receptor chains, pocket
  residues, and protein-ligand interactions for each selected representative;
- `ligand_clusters`: ligand cover labels, representative
  indicators, and coverage statistics;
- `ligand_affinity`: sequence-checked pKi or pKd and the endpoint for each
  ligand; ambiguous values are empty;
- `bindingdb_measurements`: individual Ki and Kd records, including target
  sequences and inequality signs;
- `ligand_mmp_pairs`: matched molecular pairs over unique ligand SMILES;
- `interface_membership`: interface-to-representative assignments;
- `interface_representatives`: representative full interfaces;
- `interface_half_representatives`: representative interface sides;
- `interface_clusters`: protein-interface cover labels.

Per-ligand validation is available directly through `query_table()` without
loading or joining system summaries:

```python
from plinder.core import query_table

ligands = query_table(
    "annotation",
    columns=[
        "ligand_id",
        "ligand_validation_average_rscc",
        "ligand_validation_average_rsr",
        "ligand_pocket_validation_average_rscc",
    ],
    filters=[("ligand_validation_average_rscc", ">=", 0.8)],
)
```

Use these per-ligand values to compare ligand copies. Optional system-level
summaries are available as `system_ligand_validation_*` and
`system_pocket_validation_*` columns.

The checked-in column reference below is generated from these release tables.

BindingDB's PDB/ligand cross-references can include similar, rather than exact,
targets. `ligand_affinity` therefore requires a matching receptor sequence and
one uncensored Ki or Kd endpoint before reporting a value. The individual
records remain available in `bindingdb_measurements`.
The table keeps BindingDB's curation source and DOIs so records imported from
ChEMBL can be identified. BindingDB describes different reuse terms for its
own curation and ChEMBL imports in its
[data-availability statement](https://www.bindingdb.org/rwd/bind/gkae1075.pdf).

:::{include} table.html
:::

### Table relationships

The tables can be read directly with any Parquet reader. The identifiers used
to combine them are:

- `entry_pdb_id` for entry metadata and source revisions;
- the pair (`entry_pdb_id`, `chain_asym_id`) between `entry_biounit_chains`
  and `entry_chains`;
- `system_id` for ligand systems, system validation, protein interfaces, and
  interface clusters;
- `ligand_id` for ligand annotations, pocket-representative membership, and
  ligand clusters;
- `representative_ligand_id` and `representative_system_id` for the compact
  representative tables.

All registered relationships point from a table to rows that are unique on the
join columns. Adding entry metadata, system validation, or representative
membership therefore does not multiply the rows of the starting table. See
{doc}`/examples/2_query_filter_index` for examples that select the required
tables automatically.

(protein-interface-reference)=

## Protein interfaces

`interface_annotations` has one row for an unordered pair of
protein-chain instances in a biological assembly. Its `system_id` has the form
`<pdb>__<assembly>__<chain-instance-1>--<chain-instance-2>`.
Assembly-chain IDs such as `1.A` and `2.A` distinguish repeated copies of the
same asymmetric-unit chain.

The table records both chain-instance IDs, resolved residue numbers and indices
for each side, the number of contacting residue pairs, and PRODIGY-cryst
features. Full deposited sequences and source taxonomies are in the chain and
entry tables.

`interface_representatives` stores the full-interface representatives,
while `interface_half_representatives` stores individual interface
sides. The latter is useful when one wants diverse protein surfaces without
requiring both sides of the same complex. `interface_clusters` provides
cover columns for `query_table()`, while detailed assignments are under
`interface_sampling/`.

(structure-asset-reference)=

## Structures and reconstruction

PLINDER stores one asymmetric-unit SDF for each ligand chain in
`ligand_archives/{two_char_code}.parquet`. Assembly copies are not stored because
they have the same conformation under a rigid-body transform. The archive stores
the SDF together with the PDB entry ID and asymmetric-unit ligand ID.

`PlinderSystem.reconstruct()` rebuilds selected system structures from the
deposited PDB mmCIF, the ligand rows, and `entry_biounit_chains.parquet`.
Accessing `PlinderSystem.system_cif` or `PlinderSystem.receptor_cif` performs
reconstruction when the complete system or ligand-free receptor mmCIF is not
already cached. Reconstruction options can include additional chains from the
same PDB entry.

`PlinderInterface.reconstruct()` similarly rebuilds a protein-protein interface,
and `PlinderInterface.interface_cif` returns its standard mmCIF path. The source
revision recorded in `entry_sources.parquet` is fetched from the
[wwPDB versioned archive](https://www.wwpdb.org/ftp/pdb-versioned-ftp-site) and
cached separately from the bulk release. Source PDB mmCIFs are therefore not
included by `plinder_download`; `download_pdb_mmcifs()` can prefetch selected
source revisions for offline reconstruction.

The reconstructed mmCIFs contain the atom, sequence, component, assembly, and
bond information needed to read them as self-contained PDBx/mmCIF files.
Asymmetric ligand SDFs preserve the curated bond orders. Assembly-coordinate
SDFs use the same chemistry with the recorded rigid-body transforms applied.

### Protein–DNA and protein–RNA complexes

Use the protein and nucleic-acid chain types already indexed in the release to
find mixed biological assemblies. This includes indexed short oligos, even
when PLINDER gives them a ligand role. Co-membership in an assembly does not
guarantee contact; use the structure to calculate geometric proximity:

```python
from plinder.core import (
    PlinderProteinNucleicAcidComplex,
    query_protein_nucleic_acid_assemblies,
)

assemblies = query_protein_nucleic_acid_assemblies(["4fxd", "5fkw"])
entry = assemblies.iloc[0]
complex_ = PlinderProteinNucleicAcidComplex(entry.entry_pdb_id, entry.biounit_id)
contacts = complex_.contacts(cutoff=4.5)
contacts.to_parquet("protein_na_contacts.parquet", index=False)
complex_.write_cif("protein_na_complex.cif")
```

Each contact row identifies a protein residue and a nucleotide by biological
assembly chain instance (such as `1.A`) and mmCIF `label_seq_id` (not author
residue numbering). The `pna_id` (for example `pna:4fxd__1__1.C`) scopes a
contact to one nucleic-acid chain instance, regardless of how many protein
partners it has. Distances are minimum observed heavy-atom distances in Å.
`min_distance` includes all nucleotide atoms; `base_distance` and
`backbone_distance` distinguish standard nucleobase from sugar/phosphate atoms.
For modified nucleotides, atoms whose region is not clear from the standard
atom names are reported under `other_distance`. A region distance is null if
there is no contact to that region within the cutoff. These annotations measure
proximity, not bond type. `complex_.chains` maps assembly-instance IDs to PDB
`label_asym_id` values for downstream residue mapping.

The coordinates come from the release-pinned source mmCIF unless a
`source_mmcif` path is supplied, and follow PLINDER's usual model and
alternate-location selection.

When the release includes the precomputed **4.5 Å** table, use it to avoid
reconstructing structures for bulk analyses:

```python
from plinder.core import query_protein_nucleic_acid_contacts

contacts = query_protein_nucleic_acid_contacts(["4fxd", "5fkw"])
```

This fetches only the shards for the selected PDB entries and never fetches
source coordinates. For a whole-table scan, use
`query_table("protein_nucleic_acid_contacts")`. It requires every shard listed
in the manifest, even when the query has filters. For direct Parquet reads, use
the manifest-listed files rather than scanning a potentially partial cache directory.
If the export substitutes a source from the same major revision, the shard
manifest records the entry, major, pinned minor, and actual minor in
`source_minor_revision_overrides`. The release pins themselves are unchanged.
Use the on-demand API for other cutoffs and for releases without the artifact.
There is no protein–nucleic-acid similarity search.

### Linked apo chains

`linked_apo_structures` associates a holo ligand system with ranked
deposited apo protein chains. A candidate must pass the configured pocket and
whole-chain similarity requirements for every proper ligand pocket in the holo
system. Candidates from the same PDB entry are excluded.

Ranking prefers chains with no nearby ligand-like components, then ion-only,
artifact, and other-ligand contacts. Resolution and similarity break later
ties. The release stores the assembly chain instance that was scored;
`PlinderSystem.reconstruct_linked_apo()` rebuilds its coordinates from the
recorded source entry and assembly membership.

`interface_apo_structures` applies the same idea to each side of a
protein-protein interface. Here an apo candidate is a highly similar protein
chain in a biological assembly where that chain contacts no other protein.
MMseqs alignments must cover at least 80% of both chains. The table retains
sequence identity, both coverage values, Foldseek lDDT when available, and the
exact assembly-chain instance selected for reconstruction.

(similarity-score-reference)=

## Similarity scores

### Protein alignments

`exports/protein_similarity_scores/` contains the Foldseek and MMseqs
chain-pair scores, including query and target coverage, sequence identity,
sequence similarity, and Foldseek lDDT. Percentage values are stored as
integers from 0 to 100.
`exports/monomer_similarity_scores/` adds query chains outside ligand pockets
and protein interfaces. Pass `include_monomers=True` to
`query_protein_similarity()` to read both sets of chain pairs.

For a custom structure or FASTA search, `search()` returns
`result.chain_similarity_scores`, a Parquet file of direct chain-level hits
with the same score fields. FASTA results retain the original sequence IDs.
By default, chain hits also include protein chains outside ligand pockets
and protein interfaces. Pocket and interface scores use their own targets.

The optional `alignment_cigars/` files contain full-chain CIGARs, alignment
starts, and bit-packed residue identity flags. Holo chain-pair statistics are
read from `exports/protein_similarity_scores/`.
Pocket, protein-ligand interaction, and protein-interface residue mappings
are recovered from these CIGARs and `alignment_chain_lookup` when needed.

`plinder.core.scores.query_chain_overlap()` reports the overlapping and total
residue counts for either ligand pockets or protein interfaces on a requested
pair of chains. It also reports the overlap fractions and the number of
identical residues for each available alignment backend.

`plinder.core.scores.map_chain_alignment()` reads one chain pair and
expands its CIGARs into residue positions. MMseqs rows use one-based SEQRES
positions, while Foldseek rows use zero-based indices over the resolved
coordinate residues. Gap rows can be retained or omitted.

### Ligand similarities

`exports/ligand_similarity_scores.parquet` stores the complete directed
ligand-pair table derived from the corresponding protein alignments and ligand
comparisons. Each row contains `pocket_qcov`, `pocket_fident_qcov`, `pli_qcov`,
and `sucos_shape`. Swapping query and target can change the values. Symmetric
Tanimoto similarities calculated from 1,024-bit Morgan fingerprints with
radius 2 (ECFP4) over unique canonical SMILES remain in `ligand_scores/`, which
is used to build the reciprocal chemical covers.

The Tanimoto rows contain `query_ligand_id`, `target_ligand_id`, and
`tanimoto_similarity_ecfp4_1024`; both ID columns refer to `ligand_smiles_id`
values in `annotation`.

### Protein-interface similarities

`exports/interface_similarity_scores.parquet` contains the complete directed
interface table with `iface1_qcov`, `iface2_qcov`, and their combined
`similarity` value. Swapping query and target can change the coverage.
`exports/interface_half_similarity_scores.parquet` contains directed coverage
scores of at least 30 between individual interface sides, identified by IDs ending
in `::side=1` or `::side=2`. Use `query_interface_similarity()` or
`query_half_interface_similarity()` to filter these tables from Python.

(representative-cover-reference)=

## Representative covers

- `ligand_sampling/set_cover/` contains undirected set covers for reciprocal
  Tanimoto (ECFP4) and Jaccard (MHFP6) similarity;
- `ligand_sampling/directed_set_cover/` contains directed covers for pocket,
  interaction, and pocket-weighted ligand 3D metrics;
- `interface_sampling/directed_set_cover/` contains directed covers for whole
  protein interfaces (`interface_qcov`) and interface sides
  (`interface_side_qcov`).

Each metric has files named `metric={metric}/threshold={threshold}.parquet`.
The release also includes one row per ligand in
`index/ligand_clusters.parquet` and one row per interface to
`index/interface_clusters.parquet`. `query_table()` joins these columns to the
corresponding annotation table when requested. Tanimoto columns end in
`__ligand__set_cover`; directional ligand columns end in
`__ligand__directed_set_cover`.

The Tanimoto cover uses only reciprocal edges meeting the requested threshold.
For a directional cover, representative selection first maximizes residual gain
at the requested threshold. If uncovered nodes remain above a threshold of 50,
the algorithm uses 50-percent edges before assigning remaining singletons. The
detailed file records `representative_selection_threshold` and
`assignment_threshold`, so downstream selection can distinguish strict and
fallback assignments. It also records selection order, marginal gain, and each
node's potential coverage count and fraction.

Between full clustering runs, weekly updates keep existing representatives and
cluster IDs. Changed chains, ligands, and interfaces are compared with those
representatives; a qualifying match joins an existing cluster, while an
unmatched item starts a new one. The detailed cover files describe the last
full clustering run; the index cluster tables include weekly assignments.

The cluster tables also contain `__reciprocal_component` IDs. Two items share
one ID when a path of similarities meeting the threshold in both directions
connects them; they need not be directly similar. Weekly additions receive
cover assignments immediately, while their component IDs await the next full
clustering run.

## Custom-scoring databases

`search_databases/` contains Foldseek structure and MMseqs sequence databases
for PLINDER receptor and interface chains, together with the chain mappings
used by custom scoring.

## Matched molecular pairs

`ligand_mmp_pairs` contains compact mmpdb transformations over
unique canonical ligand SMILES. Rows identify the two `ligand_smiles_id` values,
both SMILES, the transformation and shared core, cut count, heavy-atom counts,
and the fraction of each ligand contained in the shared core.
