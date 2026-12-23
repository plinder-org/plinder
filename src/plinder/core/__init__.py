# Copyright (c) 2024, Plinder Development Team
# Distributed under the terms of the Apache License 2.0
"""
The plinder.core package collects useful functions and classes for interacting
with the PLINDER dataset. It manages app configuration and will automatically
download (and / or sync) the dataset to a local cache in a lazy manner, when
particular assets are requested. Downloads come directly from the Cameo file
server and are checked against HTTP Content-Length before replacing a local
file. Cached files with matching size and Last-Modified time are reused; server
hotfixes are fetched on the next access. Force a refresh to repair local
corruption that preserves both size and modification time.

Note
----
Set the environment variable `PLINDER_OFFLINE=true` to use local files without
network access.
"""

from plinder.core.index.interface import PlinderInterface
from plinder.core.index.protein_nucleic_acid import (
    PlinderProteinNucleicAcidComplex,
    protein_nucleic_acid_contacts,
    query_protein_nucleic_acid_assemblies,
    query_protein_nucleic_acid_contacts,
)
from plinder.core.index.query import query_table
from plinder.core.index.system import PlinderSystem
from plinder.core.release import (
    RELEASE_PATHS,
    RELEASE_TABLES,
    PlinderRelease,
)
from plinder.core.utils.config import get_config
from plinder.core.utils.io import download_pdb_mmcifs, get_pdb_mmcif

__all__ = [
    "get_config",
    "get_pdb_mmcif",
    "download_pdb_mmcifs",
    "PlinderInterface",
    "PlinderProteinNucleicAcidComplex",
    "PlinderSystem",
    "protein_nucleic_acid_contacts",
    "query_protein_nucleic_acid_assemblies",
    "query_protein_nucleic_acid_contacts",
    "query_table",
    "PlinderRelease",
    "RELEASE_PATHS",
    "RELEASE_TABLES",
]
