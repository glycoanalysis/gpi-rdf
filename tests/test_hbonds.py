"""Hydrogen bonds per glycan atom (gpi_rdf.hbonds). Built from small hand-made
Turtle, so these run without ProLIF."""

import gzip
import os

from rdflib import RDF, RDFS, Graph, Literal, URIRef

from gpi_rdf.hbonds import collect, entry_rows, write
from gpi_rdf.namespaces import CC, GPI


def _hb(g, pid, label, *, asym="B", model=1, alt="A", name="HBDonor", atoms="10_20",
        context=GPI.GlycanProteinInteraction):  # fmt: skip
    slug = label.split()[0]
    node = URIRef(f"http://glycoinfo.org/pdb/{pid}/gpi/entity/2/asym/{asym}/model/{model}"
                  f"/alt/{alt}/interaction/{slug}/{atoms}")  # fmt: skip
    g.add((node, RDF.type, GPI.HydrogenBond))
    g.add((node, RDF.type, context))
    g.add((node, GPI.prolif_type, Literal(name)))
    g.add((node, RDFS.label, Literal(label, lang="en")))
    return node


def _write(out, pid, g):
    (out / "turtle").mkdir(parents=True, exist_ok=True)
    path = out / "turtle" / f"{pid}.ttl.gz"
    path.write_bytes(gzip.compress(g.serialize(format="turtle").encode()))
    return path


def test_entry_rows_counts_each_contact_once(tmp_path):
    g = Graph()
    pid = "pdb_00001abc"
    # the same contact in two models, two altlocs, implicit and as acceptor
    _hb(g, pid, "hbond-donor NAG C1 O6 - SER A613")
    _hb(g, pid, "hbond-donor NAG C1 O6 - SER A613", model=2)
    _hb(g, pid, "hbond-donor NAG C1 O6 - SER A613", alt="B")
    _hb(g, pid, "hbond-implicit-donor NAG C1 O6 - SER A613", name="ImplicitHBDonor")
    _hb(g, pid, "hbond-acceptor NAG C1 O6 - SER A613", name="HBAcceptor", atoms="10_21")
    # the same atom with another serine: a contact of its own
    _hb(g, pid, "hbond-donor NAG C1 O6 - SER A700", atoms="10_30")
    # another atom of the same residue, and a residue of another chain
    _hb(g, pid, "hbond-acceptor NAG C1 O7 - ASN A50", name="HBAcceptor", atoms="11_40")
    _hb(g, pid, "hbond-donor GAL D1 O4 - ASP A90", asym="D", atoms="12_50")
    # glycan-glycan and metal: left out
    _hb(g, pid, "hbond-donor NAG C1 O3 - BMA C2", atoms="13_60",
        context=GPI.InterChainInteraction)  # fmt: skip
    # not a hydrogen bond: left out
    _hb(g, pid, "saltbridge-anion SIA C3 O1A - ARG A5", name="Anionic", atoms="14_70")
    rows = entry_rows(_write(tmp_path, pid, g))
    assert rows == [
        ("B", "NAG", "O6", "SER", 2),
        ("B", "NAG", "O7", "ASN", 1),
        ("D", "GAL", "O4", "ASP", 1),
    ]


def test_entry_without_hbonds_is_not_parsed(tmp_path):
    p = tmp_path / "turtle" / "pdb_00002abc.ttl.gz"
    p.parent.mkdir(parents=True)
    p.write_bytes(gzip.compress(b"this is not Turtle, and has no hydrogen bond\n"))
    assert entry_rows(p) == []


def test_cache_and_graph(tmp_path):
    out = tmp_path
    g1 = Graph()
    _hb(g1, "pdb_00001abc", "hbond-donor GAL C1 O4 - ASP A90")
    _write(out, "pdb_00001abc", g1)
    g2 = Graph()
    _hb(g2, "pdb_00002abc", "hbond-donor GAL C1 O4 - ASP A91", alt="none")
    _hb(g2, "pdb_00002abc", "hbond-donor SIA E1 O9 - TYR A9", asym="E", alt="none",
        atoms="11_20")  # fmt: skip
    p2 = _write(out, "pdb_00002abc", g2)
    rows, errors = collect(out, jobs=1)
    assert errors == []
    assert rows == {
        "pdb_00001abc": [("B", "GAL", "O4", "ASP", 1)],
        "pdb_00002abc": [("B", "GAL", "O4", "ASP", 1), ("E", "SIA", "O9", "TYR", 1)],
    }
    cache = out / "hbond-atoms" / "pdb_00002abc.tsv"
    assert cache.exists()

    # the cache is used while the Turtle is unchanged ...
    lines = cache.read_text().splitlines()
    cache.write_text("\n".join(lines[:2]) + "\n")  # drop the SIA row
    rows, _ = collect(out, jobs=1)
    assert rows["pdb_00002abc"] == [("B", "GAL", "O4", "ASP", 1)]
    # ... and read again when the Turtle changes
    st = p2.stat()
    os.utime(p2, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    rows, _ = collect(out, jobs=1)
    assert ("E", "SIA", "O9", "TYR", 1) in rows["pdb_00002abc"]

    # an entry that is gone takes its cache with it
    p2.unlink()
    rows, _ = collect(out, jobs=1)
    assert not cache.exists()
    assert list(rows) == ["pdb_00001abc"]

    path, triples, errors = write(out, jobs=1)
    hb = Graph().parse(path)
    assert len(hb) == triples == 7
    node = URIRef(
        "http://glycoinfo.org/gpi/stats/hbond-atoms/pdb_00001abc/B/GAL/O4/ASP"
    )
    assert (node, RDF.type, GPI.HBondAtomCount) in hb
    assert hb.value(node, GPI.about_entry) == URIRef(
        "http://glycoinfo.org/pdb/pdb_00001abc"
    )
    assert hb.value(node, GPI.label_asym_id) == Literal("B")
    assert hb.value(node, GPI.glycan_comp) == CC.GAL
    assert hb.value(node, GPI.glycan_atom_name) == Literal("O4")
    assert hb.value(node, GPI.partner_comp) == CC.ASP
    assert int(hb.value(node, GPI.contact_count)) == 1
