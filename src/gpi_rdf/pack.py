"""Bulk file, dataset description and size statistics."""

from __future__ import annotations

import datetime as dt
import os
import tarfile
from importlib.resources import files
from pathlib import Path

from rdflib import RDF, RDFS, XSD, Graph, Literal, URIRef

from . import __version__
from .figures import install as install_vis
from .geometry import write as write_geometry
from .hbonds import write as write_hbonds
from .namespaces import CCBY, DATASET, DCAT, DCTERMS, GPI, PAV, PROV, VOID
from .output import read_manifest

DEFAULT_PUBLIC_BASE = "https://public.glyconavi.org/gpi"


def stats(out: Path) -> dict:
    """Counts and sizes of the published output."""
    rows = read_manifest(out)
    ok = [r for r in rows.values() if (out / "turtle" / f"{r['pid']}.ttl.gz").exists()]
    status: dict[str, int] = {}
    for r in rows.values():
        status[r["status"]] = status.get(r["status"], 0) + 1
    turtle = list((out / "turtle").glob("*.ttl.gz"))
    figs = list((out / "figures").glob("*/*.html"))
    return {
        "entries": len(turtle),
        "status": status,
        "triples": sum(int(r.get("triples") or 0) for r in ok),
        "interactions": sum(int(r.get("interactions") or 0) for r in ok),
        "turtle_gz_bytes": sum(f.stat().st_size for f in turtle),
        "figures": len(figs),
        "figure_bytes": sum(f.stat().st_size for f in figs),
    }


def dataset_graph(
    out: Path, public_base: str = DEFAULT_PUBLIC_BASE, extra_triples: int = 0
) -> Graph:
    """extra_triples: triples of the other files loaded with the entries
    (chpi-geometry.ttl, hbond-atoms.ttl), counted into void:triples."""
    s = stats(out)
    g = Graph()
    for p, ns in [("void", VOID), ("dcat", DCAT), ("dcterms", DCTERMS), ("pav", PAV),
                  ("prov", PROV), ("gpi", GPI)]:  # fmt: skip
        g.bind(p, ns)
    ds = DATASET
    dump = URIRef(f"{public_base}/turtle/gpi.tar.gz")
    today = Literal(dt.date.today(), datatype=XSD.date)
    for t in (VOID.Dataset, DCAT.Dataset):
        g.add((ds, RDF.type, t))
    g.add((ds, DCTERMS.title, Literal("GlycoNAVI glycan interactions (GPI)", lang="en")))  # fmt: skip
    g.add((ds, RDFS.label, Literal("GlycoNAVI glycan interactions (GPI)", lang="en")))  # fmt: skip
    g.add((ds, DCTERMS.identifier, Literal("gpi")))
    g.add((ds, DCTERMS.description, Literal(
        "Typed, geometry-based non-covalent interactions of the glycans of PDB "
        "entries (TCarp) -- with protein residues, with metal ions, and with other "
        "saccharide residues of the same chain, of another chain or of the same "
        "residue -- for every model and alternate conformer, computed with "
        "glycoanalysis/ProLIF. CH-pi, hydrogen bonds, salt bridges, hydrophobic "
        "contacts, pi stacking, cation-pi, halogen bonds, van der Waals contacts and "
        "metal coordination. Every interaction carries one class for what the atoms "
        "do and one for what the two partners are; van der Waals and hydrophobic "
        "contacts are computed against protein and metal only.",
        lang="en")))  # fmt: skip
    g.add((ds, DCTERMS.license, CCBY))
    g.add((ds, DCTERMS.publisher, URIRef("https://glyconavi.org/")))
    g.add((ds, DCTERMS.modified, today))
    g.add((ds, PAV.version, Literal(today)))
    g.add((ds, PAV.createdWith, URIRef("https://github.com/glycoanalysis/gpi-rdf")))
    g.add((ds, PROV.wasDerivedFrom, URIRef("https://www.wwpdb.org/")))
    g.add((ds, VOID.vocabulary, URIRef(str(GPI))))
    g.add((ds, VOID.sparqlEndpoint, URIRef("https://sparql.glyconavi.org/sparql")))
    g.add((ds, VOID.dataDump, dump))
    g.add((ds, VOID.triples, Literal(s["triples"] + extra_triples)))
    g.add((ds, VOID.entities, Literal(s["entries"])))
    dist = URIRef(f"{public_base}/turtle/gpi.tar.gz#distribution")
    g.add((ds, DCAT.distribution, dist))
    g.add((dist, RDF.type, DCAT.Distribution))
    g.add((dist, DCAT.downloadURL, dump))
    g.add((dist, DCAT.mediaType, Literal("application/gzip")))
    g.add((dist, DCTERMS["format"], Literal("text/turtle, one gzipped file per PDB entry")))  # fmt: skip
    g.add((dist, DCTERMS.license, CCBY))
    g.add((dist, PAV.version, Literal(__version__)))
    return g


def pack(out: Path, public_base: str = DEFAULT_PUBLIC_BASE, jobs: int = 4) -> Path:
    """Write OUT/gpi.ttl, OUT/chpi-geometry.ttl, OUT/hbond-atoms.ttl,
    OUT/dataset.ttl and OUT/gpi.tar.gz (all Turtle, the vocabulary, the CH-pi
    geometry bins, the hydrogen-bond atom counts, the dataset description and
    the manifest)."""
    (out / "gpi.ttl").write_text(files("gpi_rdf.data").joinpath("gpi.ttl").read_text())
    if (out / "figures").is_dir():  # also when pack runs without a batch
        install_vis(out / "figures")
    _geo, geo_triples, _errors = write_geometry(out, jobs)
    _hb, hb_triples, _hb_errors = write_hbonds(out, jobs)
    dataset_graph(out, public_base, geo_triples + hb_triples).serialize(
        out / "dataset.ttl", format="turtle"
    )
    tar = out / "gpi.tar.gz"
    tmp = out / ".gpi.tar.gz.tmp"
    with tarfile.open(tmp, "w:gz") as tf:
        for name in (
            "gpi.ttl",
            "chpi-geometry.ttl",
            "hbond-atoms.ttl",
            "dataset.ttl",
            "manifest.tsv",
        ):
            if (out / name).exists():
                tf.add(out / name, arcname=f"gpi/{name}")
        for f in sorted((out / "turtle").glob("*.ttl.gz")):
            tf.add(f, arcname=f"gpi/turtle/{f.name}")
    os.replace(tmp, tar)
    return tar
