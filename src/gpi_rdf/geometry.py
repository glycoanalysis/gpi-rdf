"""CH-pi geometry over the whole output, counted in bins when the output is packed.

The statistics page of GlycoNAVI shows, for each sugar and aromatic residue, how
CH-pi contacts are spread over the hydrogen-to-ring-centroid distance and the
C-H...centroid angle. Counting that with SPARQL over the loaded graph joins two
measurement nodes for every CH-pi interaction of the PDB, which takes minutes on
the public endpoint (2026-12-25). pack counts it from the Turtle instead and
writes the bins as OUT/chpi-geometry.ttl, a few thousand small nodes that are
loaded with the rest.

What is counted:

- ProLIF's CHPi only. CHPiRing describes the same atoms with the same four
  measurements (gpi-rdf#19), so counting both would count each contact twice.
- Glycan-protein interactions only (gpi:GlycanProteinInteraction).
- One contact per entry, glycan residue, C-H carbon and ring residue: the
  interaction label without model and altloc. The first model and altloc that
  has it gives the measurements, so NMR ensembles and alternate conformers do
  not weigh more than one crystal structure.
- Bins of 0.1 angstrom (distance) and 5 degrees (angle), by the lower bound.

The rows of each entry are cached in OUT/geometry/{pid}.tsv and read again while
the entry's Turtle is unchanged, so a weekly pack parses only the new entries.
"""

from __future__ import annotations

import gzip
import math
import os
import re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from rdflib import RDF, RDFS, XSD, Graph, Literal, URIRef

from .namespaces import CC, CCBY, DCTERMS, GPI, SIO, bind

H_STEP = 0.1  # angstrom
ANGLE_STEP = 5  # degree
CACHE_FORMAT = "chpi-geometry 1"
BIN_BASE = "http://glycoinfo.org/gpi/stats/chpi-geometry"

_PROFILE = re.compile(r"/model/(\d+)/alt/([^/]+)/interaction/")


def _comp(node) -> str:
    s = str(node)
    return s.rsplit("/", 1)[-1] if s.startswith(str(CC)) else s


def entry_rows(path: Path) -> list[tuple[str, str, str, float, float]]:
    """(contact, glycan comp, partner comp, h_distance, chpi_angle) of one
    entry's CH-pi contacts with protein, one row per contact."""
    raw = gzip.decompress(path.read_bytes())
    if b"CHCentroidAngle" not in raw:  # most entries: no parse needed
        return []
    g = Graph()
    g.parse(data=raw, format="turtle")
    best: dict[str, tuple] = {}
    for node in g.subjects(GPI.prolif_type, Literal("CHPi")):
        if (node, RDF.type, GPI.GlycanProteinInteraction) not in g:
            continue
        m = _PROFILE.search(str(node))
        order = (int(m.group(1)), m.group(2)) if m else (math.inf, "")
        h = a = None
        for meas in g.objects(node, SIO.SIO_000216):
            value = g.value(meas, SIO.SIO_000300)
            if value is None:
                continue
            if (meas, RDF.type, GPI.HydrogenCentroidDistance) in g:
                h = float(value)
            elif (meas, RDF.type, GPI.CHCentroidAngle) in g:
                a = float(value)
        if h is None or a is None:
            continue
        label = str(g.value(node, RDFS.label) or node)
        row = (order, label, _comp(g.value(node, GPI.glycan_comp)),
               _comp(g.value(node, GPI.partner_comp)), h, a)  # fmt: skip
        if label not in best or order < best[label][0]:
            best[label] = row
    return [r[1:] for r in sorted(best.values(), key=lambda r: r[1])]


def _cache_path(out: Path, pid: str) -> Path:
    return out / "geometry" / f"{pid}.tsv"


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
        label, gcomp, pcomp, h, a = line.split("\t")
        rows.append((label, gcomp, pcomp, float(h), float(a)))
    return rows


def _write_cache(cache: Path, stamp: str, rows: list[tuple]) -> None:
    cache.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_name(f".{cache.name}.tmp")
    body = "".join(f"{label}\t{g}\t{p}\t{h}\t{a}\n" for label, g, p, h, a in rows)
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


def collect(out: Path, jobs: int = 4) -> tuple[dict[tuple, list], list[str]]:
    """Bins of the whole output: {(glycan comp, partner comp, h bin, angle bin):
    [contacts, set of entries]}, and the entries that could not be read."""
    turtle = sorted((out / "turtle").glob("*.ttl.gz"))
    have = {t.name.removesuffix(".ttl.gz") for t in turtle}
    for cache in (
        (out / "geometry").glob("*.tsv") if (out / "geometry").is_dir() else []
    ):
        if cache.stem not in have:  # the entry was removed
            cache.unlink()
    bins: dict[tuple, list] = defaultdict(lambda: [0, set()])
    errors: list[str] = []
    work = [(str(t), str(out)) for t in turtle]
    if jobs > 1 and len(work) > 1:
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            results = ex.map(_rows_for, work, chunksize=64)
            _add(results, bins, errors)
    else:
        _add(map(_rows_for, work), bins, errors)
    return dict(bins), errors


def _add(results, bins, errors) -> None:
    for pid, rows, err in results:
        if err:
            errors.append(f"{pid}\t{err}")
        for _label, gcomp, pcomp, h, a in rows:
            hb = round(math.floor(h / H_STEP + 1e-9) * H_STEP, 1)
            ab = int(math.floor(a / ANGLE_STEP + 1e-9) * ANGLE_STEP)
            b = bins[gcomp, pcomp, hb, ab]
            b[0] += 1
            b[1].add(pid)


def bins_graph(bins: dict[tuple, list]) -> Graph:
    """The bins as RDF (gpi:CHPiGeometryBin)."""
    g = Graph()
    bind(g)
    for (gcomp, pcomp, hb, ab), (n, entries) in sorted(bins.items()):
        key = f"{gcomp}.{pcomp}.h{hb:.1f}.a{ab}"
        node = URIRef(f"{BIN_BASE}/{gcomp}/{pcomp}/h{hb:.1f}/a{ab}")
        g.add((node, RDF.type, GPI.CHPiGeometryBin))
        g.add((node, DCTERMS.identifier, Literal(f"chpi-geometry.{key}")))
        g.add((node, RDFS.label, Literal(
            f"CH-pi {gcomp} - {pcomp}: H...centroid {hb:.1f}-{hb + H_STEP:.1f} A, "
            f"C-H...centroid {ab}-{ab + ANGLE_STEP} deg", lang="en")))  # fmt: skip
        g.add((node, GPI.glycan_comp, CC[gcomp]))
        g.add((node, GPI.partner_comp, CC[pcomp]))
        g.add((node, GPI.h_distance_min, Literal(f"{hb:.1f}", datatype=XSD.decimal)))
        g.add((node, GPI.chpi_angle_min, Literal(ab)))
        g.add((node, GPI.contact_count, Literal(n)))
        g.add((node, GPI.entry_count, Literal(len(entries))))
        g.add((node, DCTERMS.license, CCBY))
    return g


def write(out: Path, jobs: int = 4) -> tuple[Path, int, list[str]]:
    """Write OUT/chpi-geometry.ttl; returns the path, its triples and the
    entries that could not be read (listed in OUT/geometry/errors.tsv)."""
    bins, errors = collect(out, jobs)
    g = bins_graph(bins)
    path = out / "chpi-geometry.ttl"
    tmp = out / ".chpi-geometry.ttl.tmp"
    g.serialize(tmp, format="turtle")
    os.replace(tmp, path)
    err = out / "geometry" / "errors.tsv"
    if errors:
        err.parent.mkdir(parents=True, exist_ok=True)
        err.write_text("".join(f"{e}\n" for e in errors))
    elif err.exists():
        err.unlink()
    return path, len(g), errors
