"""Which atom of a sugar makes the hydrogen bonds with which amino acid, counted
when the output is packed.

The statistics page of GlycoNAVI shows, for each sugar, which of its atoms (O2,
O3, O4, O6, the N-acetyl group, ...) form hydrogen bonds with which protein
residue, separately for glycans attached to the protein, ligands and detergents.
The atom name is only in the interaction's label (gpi:glycan_atom points to an
atom_site node), and the role of a glycan comes from TCarp, so counting that with
SPARQL parses the label of the 640,000 hydrogen bonds and joins each to TCarp,
which does not finish within minutes on the public endpoint (2026-12-25). pack
counts the atoms from the Turtle instead and writes one small node per entry,
glycan chain (label_asym_id), sugar, atom and partner residue as
OUT/hbond-atoms.ttl; a query then joins those nodes to TCarp by entry and chain,
the way the residue summaries are joined.

What is counted:

- ProLIF's HBDonor, HBAcceptor, ImplicitHBDonor and ImplicitHBAcceptor between a
  glycan and a protein residue (gpi:GlycanProteinInteraction). Explicit and
  implicit hydrogen bonds of the same atoms are the same contact (gpi-rdf#20),
  and so are donor and acceptor of the same two atoms.
- The glycan atom is the heavy atom of the glycan side (the donor or the
  acceptor); hydrogens are not written.
- One contact per entry, glycan chain, glycan residue, glycan atom and partner
  residue: models and altlocs do not count again, so NMR ensembles and
  alternate conformers do not weigh more than one crystal structure.

The rows of each entry are cached in OUT/hbond-atoms/{pid}.tsv and read again
while the entry's Turtle is unchanged, so a weekly pack parses only the new
entries.
"""

from __future__ import annotations

import gzip
import os
import re
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from urllib.parse import quote

from rdflib import RDF, RDFS, Graph, Literal, URIRef

from .namespaces import CC, GPI, bind

CACHE_FORMAT = "hbond-atoms 1"
CACHE_DIR = "hbond-atoms"
NODE_BASE = "http://glycoinfo.org/gpi/stats/hbond-atoms"
HBOND_TYPES = ("HBDonor", "HBAcceptor", "ImplicitHBDonor", "ImplicitHBAcceptor")

_ASYM = re.compile(r"/entity/[^/]+/asym/([^/]+)/model/")


def entry_rows(path: Path) -> list[tuple[str, str, str, str, int]]:
    """(glycan label_asym_id, glycan comp, glycan atom, partner comp, contacts)
    of one entry's hydrogen bonds with protein residues."""
    raw = gzip.decompress(path.read_bytes())
    if b"HBDonor" not in raw and b"HBAcceptor" not in raw:
        return []
    g = Graph()
    g.parse(data=raw, format="turtle")
    contacts: set[tuple[str, str, str, str, str, str]] = set()
    for name in HBOND_TYPES:
        for node in g.subjects(GPI.prolif_type, Literal(name)):
            if (node, RDF.type, GPI.GlycanProteinInteraction) not in g:
                continue
            m = _ASYM.search(str(node))
            label = g.value(node, RDFS.label)
            if not m or label is None:
                continue
            # "hbond-donor NAG C1 O6 - SER B613": slug, sugar, residue, atom
            left, sep, right = str(label).partition(" - ")
            parts, partner = left.split(), right.split()
            if not sep or len(parts) != 4 or len(partner) != 2:
                continue
            _slug, gcomp, gres, atom = parts
            pcomp, pres = partner
            contacts.add((m.group(1), gcomp, gres, atom, pcomp, pres))
    counts = Counter((asym, gcomp, atom, pcomp) for asym, gcomp, _g, atom, pcomp, _p in contacts)  # fmt: skip
    return [(*k, n) for k, n in sorted(counts.items())]


def _cache_path(out: Path, pid: str) -> Path:
    return out / CACHE_DIR / f"{pid}.tsv"


def _stamp(ttl: Path) -> str:
    st = ttl.stat()
    return f"# {CACHE_FORMAT} {st.st_mtime_ns} {st.st_size}"


def _read_cache(cache: Path, stamp: str) -> list[tuple] | None:
    try:
        lines = cache.read_text().splitlines()
    except OSError:
        return None
    if not lines or lines[0] != stamp:
        return None
    rows = []
    for line in lines[1:]:
        asym, gcomp, atom, pcomp, n = line.split("\t")
        rows.append((asym, gcomp, atom, pcomp, int(n)))
    return rows


def _write_cache(cache: Path, stamp: str, rows: list[tuple]) -> None:
    cache.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_name(f".{cache.name}.tmp")
    body = "".join("\t".join(map(str, r)) + "\n" for r in rows)
    tmp.write_text(f"{stamp}\n{body}")
    os.replace(tmp, cache)


def _rows_for(args: tuple[str, str]) -> tuple[str, list[tuple], str | None]:
    ttl, out = Path(args[0]), Path(args[1])
    pid = ttl.name.removesuffix(".ttl.gz")
    stamp = _stamp(ttl)
    cache = _cache_path(out, pid)
    rows = _read_cache(cache, stamp)
    if rows is not None:
        return pid, rows, None
    try:
        rows = entry_rows(ttl)
    except Exception as e:  # noqa: BLE001  one bad file must not stop pack
        return pid, [], f"{type(e).__name__}: {e}"
    _write_cache(cache, stamp, rows)
    return pid, rows, None


def collect(out: Path, jobs: int = 4) -> tuple[dict[str, list], list[str]]:
    """{pid: rows} of the whole output, and the entries that could not be read."""
    turtle = sorted((out / "turtle").glob("*.ttl.gz"))
    have = {t.name.removesuffix(".ttl.gz") for t in turtle}
    cdir = out / CACHE_DIR
    for cache in cdir.glob("*.tsv") if cdir.is_dir() else []:
        if cache.stem not in have:  # the entry was removed
            cache.unlink()
    work = [(str(t), str(out)) for t in turtle]
    if jobs > 1 and len(work) > 1:
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            results = list(ex.map(_rows_for, work, chunksize=64))
    else:
        results = list(map(_rows_for, work))
    rows = {pid: r for pid, r, _err in results if r}
    errors = [f"{pid}\t{err}" for pid, _r, err in results if err]
    return rows, errors


def counts_graph(rows: dict[str, list]) -> Graph:
    """The counts as RDF (gpi:HBondAtomCount), one node per entry, glycan chain,
    sugar, glycan atom and partner residue."""
    g = Graph()
    bind(g)
    for pid in sorted(rows):
        entry = URIRef(f"http://glycoinfo.org/pdb/{pid}")
        for asym, gcomp, atom, pcomp, n in rows[pid]:
            node = URIRef(f"{NODE_BASE}/{pid}/{quote(asym, safe='')}/{quote(gcomp, safe='')}"
                          f"/{quote(atom, safe='')}/{quote(pcomp, safe='')}")  # fmt: skip
            g.add((node, RDF.type, GPI.HBondAtomCount))
            g.add((node, GPI.about_entry, entry))
            g.add((node, GPI.label_asym_id, Literal(asym)))
            g.add((node, GPI.glycan_comp, CC[gcomp]))
            g.add((node, GPI.glycan_atom_name, Literal(atom)))
            g.add((node, GPI.partner_comp, CC[pcomp]))
            g.add((node, GPI.contact_count, Literal(n)))
    return g


def write(out: Path, jobs: int = 4) -> tuple[Path, int, list[str]]:
    """Write OUT/hbond-atoms.ttl; returns the path, its triples and the entries
    that could not be read (listed in OUT/hbond-atoms/errors.tsv)."""
    rows, errors = collect(out, jobs)
    g = counts_graph(rows)
    path = out / "hbond-atoms.ttl"
    tmp = out / ".hbond-atoms.ttl.tmp"
    g.serialize(tmp, format="turtle")
    os.replace(tmp, path)
    err = out / CACHE_DIR / "errors.tsv"
    if errors:
        err.parent.mkdir(parents=True, exist_ok=True)
        err.write_text("".join(f"{e}\n" for e in errors))
    elif err.exists():
        err.unlink()
    return path, len(g), errors
