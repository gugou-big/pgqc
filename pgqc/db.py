"""Database registry: what pgqc needs, where it is, which version was used.

Offline-first by design: ``download`` only prints where a database comes from
and what to verify, it does not fetch hundreds of gigabytes.  Every entry
records the version/date fields that must be copied into the report so a result
can be reproduced.
"""

from __future__ import annotations

import os
from typing import Any, Dict, List, Optional

from . import config as config_mod


class CatalogEntry:
    """One required database."""

    def __init__(self, key: str, title: str, used_by: str, size: str,
                 source: str, cfg_key: str, required: bool = True,
                 version_hint: str = "", notes: str = ""):
        self.key = key
        self.title = title
        self.used_by = used_by
        self.size = size
        self.source = source
        self.cfg_key = cfg_key
        self.required = required
        self.version_hint = version_hint
        self.notes = notes

    def path(self, cfg: Dict[str, Any]) -> str:
        return config_mod.get(cfg, self.cfg_key, "") or ""

    def to_dict(self, cfg: Dict[str, Any]) -> Dict[str, Any]:
        p = self.path(cfg)
        return {
            "key": self.key,
            "title": self.title,
            "used_by": self.used_by,
            "size": self.size,
            "source": self.source,
            "config_key": self.cfg_key,
            "path": p,
            "configured": bool(p),
            "exists": bool(p) and os.path.exists(p),
            "required": self.required,
            "version_hint": self.version_hint,
            "notes": self.notes,
        }


CATALOG: Dict[str, CatalogEntry] = {
    "taxdump": CatalogEntry(
        "taxdump", "NCBI taxonomy dump", "validate, qc1, qc2", "~500 MB",
        "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz",
        "databases.taxdump", version_hint="taxdump.tar.gz mtime",
        notes="needed to resolve species/taxid and to rank QC2 hits"),
    "sylph_gtdb": CatalogEntry(
        "sylph_gtdb", "Sylph GTDB r232 database", "qc1 (prokaryotes)", "~19 GB",
        "sylph prebuilt databases (GTDB r232, c=200)",
        "databases.sylph_gtdb", version_hint="database build date"),
    "sylph_euk": CatalogEntry(
        "sylph_euk", "Sylph eukaryotic database", "qc1 (eukaryotes)", "TBD",
        "sylph prebuilt databases (eukaryotes)",
        "databases.sylph_euk", version_hint="database build date"),
    "sylph_viral": CatalogEntry(
        "sylph_viral", "Sylph viral database", "qc1 (viruses)", "170 MB",
        "sylph prebuilt databases (viruses)",
        "databases.sylph_viral", required=False,
        notes="OFF by default: viral abundances are normalised inside the viral "
              "query, so a virus the target itself carries (e.g. human endogenous "
              "retroviruses) can outrank the real species"),
    "fcs_gx": CatalogEntry(
        "fcs_gx", "FCS-GX database", "qc2", "464 GiB",
        "NCBI FCS-GX official distribution", "databases.fcs_gx",
        version_hint="all.meta.jsonl build-date",
        notes="must be resident in memory; measured load ~2 h, full run ~3 h 20 min "
              "on a 937 GiB machine"),
    "univec": CatalogEntry(
        "univec", "UniVec (vector/adapter)", "qc2", "small",
        "https://ftp.ncbi.nlm.nih.gov/pub/UniVec/",
        "databases.univec", version_hint="UniVec release date"),
    "genome_size": CatalogEntry(
        "genome_size", "Species genome sizes", "qc4", "small",
        "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/species_genome_size.txt.gz",
        "databases.genome_size", version_hint="file mtime"),
}


def list_databases(cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    return [e.to_dict(cfg) for e in CATALOG.values()]


def describe(key: str, cfg: Dict[str, Any]) -> Dict[str, Any]:
    if key not in CATALOG:
        raise KeyError(f"unknown database {key!r}; known: {sorted(CATALOG)}")
    return CATALOG[key].to_dict(cfg)


def check(keys: List[str], cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Report which databases are configured and present."""
    entries = []
    all_ok = True
    for key in keys:
        if key not in CATALOG:
            entries.append({"key": key, "ok": False, "problem": "unknown database"})
            all_ok = False
            continue
        e = CATALOG[key]
        p = e.path(cfg)
        if not p:
            ok = not e.required
            problem = "" if ok else f"not configured (set {e.cfg_key})"
        elif not os.path.exists(p):
            ok = False
            problem = f"path does not exist: {p}"
        else:
            ok, problem = True, ""
        if not ok:
            all_ok = False
        entries.append({
            "key": key, "ok": ok, "problem": problem,
            "path": p, "required": e.required, "size": e.size,
        })
    return {"all_ok": all_ok, "databases": entries}


def download_hint(key: str, cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Where a database comes from and where to put it.

    Nothing is fetched: the FCS-GX database alone is 464 GiB and most users are
    on a cluster without outbound access.  The report records the path and
    version the user configured, so this is enough for reproducibility.
    """
    if key not in CATALOG:
        raise KeyError(f"unknown database {key!r}; known: {sorted(CATALOG)}")
    e = CATALOG[key]
    return {
        "key": key,
        "title": e.title,
        "source": e.source,
        "size": e.size,
        "config_key": e.cfg_key,
        "current_path": e.path(cfg),
        "instructions": [
            f"1. obtain the database from: {e.source}",
            f"2. place it on the machine that will run pgqc (size: {e.size})",
            f"3. set {e.cfg_key} in the config file or "
            f"PGQC_{e.cfg_key.replace('.', '_').upper()} in the environment",
            f"4. run: pgqc db check {key}",
        ],
        "notes": e.notes,
    }


def version_record(cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    """The database block written into every report."""
    out = []
    for e in CATALOG.values():
        p = e.path(cfg)
        if not p:
            continue
        out.append({
            "key": e.key,
            "title": e.title,
            "path": p,
            "exists": os.path.exists(p),
            "version_hint": e.version_hint,
            "mtime": (os.path.getmtime(p) if os.path.exists(p) else None),
        })
    return out
