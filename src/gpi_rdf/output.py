"""Layout of the output directory and atomic placement of one entry.

OUT/
  turtle/{pid}.ttl.gz        one file per entry (loaded into Virtuoso)
  figures/{pid}/*.html       2D interaction diagrams
  invalid/{pid}.ttl.gz       graphs that failed SHACL, with {pid}.shacl.txt
  manifest.tsv               one row per entry ever processed
  logs/run-*.tsv             one file per batch run
  chpi-geometry.ttl          CH-pi geometry bins of the whole output (pack)
  geometry/{pid}.tsv         CH-pi contacts of one entry, cached by pack
  hbond-atoms.ttl            hydrogen bonds per glycan atom and partner residue (pack)
  hbond-atoms/{pid}.tsv      the same of one entry, cached by pack
"""

from __future__ import annotations

import csv
import gzip
import os
import shutil
from pathlib import Path

from rdflib import Graph

MANIFEST_FIELDS = [
    "pid",
    "status",
    "interactions",
    "summaries",
    "conformers",
    "triples",
    "bytes",
    "figures",
    "seconds",
    "revision_date",
    "updated",
    "message",
]


def write_gz_atomic(g: Graph, path: Path) -> int:
    """Serialise as gzipped Turtle via a temporary file; returns the size."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp")
    data = g.serialize(format="turtle").encode()
    with gzip.open(tmp, "wb", compresslevel=6) as fh:
        fh.write(data)
    os.replace(tmp, path)
    return path.stat().st_size


def replace_dir(src: Path, dst: Path) -> None:
    """Move src to dst, replacing dst."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    old = dst.with_name(f".{dst.name}.old")
    if old.exists():
        shutil.rmtree(old)
    if dst.exists():
        dst.rename(old)
    shutil.move(str(src), str(dst))
    if old.exists():
        shutil.rmtree(old)


def remove_entry(out: Path, pid: str) -> bool:
    """Remove the published output of an entry; True if anything was removed."""
    removed = False
    for f in (out / "turtle" / f"{pid}.ttl.gz", out / "invalid" / f"{pid}.ttl.gz",
              out / "invalid" / f"{pid}.shacl.txt"):  # fmt: skip
        if f.exists():
            f.unlink()
            removed = True
    d = out / "figures" / pid
    if d.exists():
        shutil.rmtree(d)
        removed = True
    return removed


def read_manifest(out: Path) -> dict[str, dict]:
    path = out / "manifest.tsv"
    if not path.exists():
        return {}
    with path.open() as fh:
        return {r["pid"]: r for r in csv.DictReader(fh, delimiter="\t")}


def write_manifest(out: Path, rows: dict[str, dict]) -> None:
    path = out / "manifest.tsv"
    tmp = path.with_name(".manifest.tsv.tmp")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, MANIFEST_FIELDS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for pid in sorted(rows):
            w.writerow(rows[pid])
    os.replace(tmp, path)
