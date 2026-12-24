"""CH-pi geometry bins (gpi_rdf.geometry). Built from small hand-made Turtle,
so these run without ProLIF."""

import gzip
import os

from rdflib import RDF, RDFS, Graph, Literal, URIRef

from gpi_rdf.geometry import collect, entry_rows, write
from gpi_rdf.namespaces import CC, GPI, SIO


def _chpi(g, pid, model, alt, label, gcomp, pcomp, h, a, *, slug="chpi",
          name="CHPi", context=GPI.GlycanProteinInteraction, atoms="10_20"):  # fmt: skip
    node = URIRef(f"http://glycoinfo.org/pdb/{pid}/gpi/entity/2/asym/B/model/{model}"
                  f"/alt/{alt}/interaction/{slug}/{atoms}")  # fmt: skip
    g.add((node, RDF.type, GPI.CHPiInteraction))
    g.add((node, RDF.type, context))
    g.add((node, GPI.prolif_type, Literal(name)))
    g.add((node, RDFS.label, Literal(label, lang="en")))
    g.add((node, GPI.glycan_comp, CC[gcomp]))
    g.add((node, GPI.partner_comp, CC[pcomp]))
    for key, cls, v in (("h_distance", GPI.HydrogenCentroidDistance, h),
                        ("chpi_angle", GPI.CHCentroidAngle, a),
                        ("distance", GPI.InteratomicDistance, h + 1)):  # fmt: skip
        m = URIRef(f"{node}/{key}")
        g.add((node, SIO.SIO_000216, m))
        g.add((m, RDF.type, cls))
        g.add((m, SIO.SIO_000300, Literal(v)))


def _write(out, pid, g):
    (out / "turtle").mkdir(parents=True, exist_ok=True)
    path = out / "turtle" / f"{pid}.ttl.gz"
    path.write_bytes(gzip.compress(g.serialize(format="turtle").encode()))
    return path


def test_entry_rows_counts_each_contact_once(tmp_path):
    g = Graph()
    pid = "pdb_00001abc"
    # the same contact in two models and two altlocs: the first model, altloc A
    _chpi(g, pid, 2, "A", "chpi BMA B2 C3 - TRP A60", "BMA", "TRP", 3.10, 150.0)
    _chpi(g, pid, 1, "B", "chpi BMA B2 C3 - TRP A60", "BMA", "TRP", 3.20, 151.0)
    _chpi(g, pid, 1, "A", "chpi BMA B2 C3 - TRP A60", "BMA", "TRP", 3.55, 142.0)
    # CHPiRing is the same contact again (gpi-rdf#19): left out
    _chpi(g, pid, 1, "A", "chpi-ring BMA B2 C3 - TRP A60", "BMA", "TRP", 3.55, 142.0,
          slug="chpi-ring", name="CHPiRing")  # fmt: skip
    # glycan-glycan CH-pi: left out
    _chpi(g, pid, 1, "A", "chpi GAL B3 C4 - PNP B1", "GAL", "PNP", 3.0, 160.0,
          context=GPI.InterChainInteraction, atoms="30_40")  # fmt: skip
    # another C-H of the same residue: a contact of its own
    _chpi(
        g,
        pid,
        1,
        "A",
        "chpi BMA B2 C5 - TRP A60",
        "BMA",
        "TRP",
        3.04,
        120.0,
        atoms="11_20",
    )
    rows = entry_rows(_write(tmp_path, pid, g))
    assert rows == [
        ("chpi BMA B2 C3 - TRP A60", "BMA", "TRP", 3.55, 142.0),
        ("chpi BMA B2 C5 - TRP A60", "BMA", "TRP", 3.04, 120.0),
    ]


def test_entry_without_chpi_is_not_parsed(tmp_path):
    p = tmp_path / "turtle" / "pdb_00002abc.ttl.gz"
    p.parent.mkdir(parents=True)
    p.write_bytes(gzip.compress(b"this is not Turtle, and has no CH-pi\n"))
    assert entry_rows(p) == []


def test_bins_cache_and_graph(tmp_path):
    out = tmp_path
    g1 = Graph()
    _chpi(
        g1,
        "pdb_00001abc",
        1,
        "A",
        "chpi BMA B2 C3 - TRP A60",
        "BMA",
        "TRP",
        3.55,
        142.0,
    )
    _chpi(g1, "pdb_00001abc", 1, "A", "chpi BMA B2 C5 - TRP A60", "BMA", "TRP", 3.51, 144.9,
          atoms="11_20")  # fmt: skip
    _write(out, "pdb_00001abc", g1)
    g2 = Graph()
    _chpi(
        g2,
        "pdb_00002abc",
        1,
        "none",
        "chpi BMA C2 C3 - TRP A61",
        "BMA",
        "TRP",
        3.59,
        140.0,
    )
    _chpi(g2, "pdb_00002abc", 1, "none", "chpi GAL C3 C4 - TYR A9", "GAL", "TYR", 2.95, 165.0,
          atoms="12_20")  # fmt: skip
    p2 = _write(out, "pdb_00002abc", g2)
    bins, errors = collect(out, jobs=1)
    assert errors == []
    assert bins[("BMA", "TRP", 3.5, 140)][0] == 3
    assert bins[("BMA", "TRP", 3.5, 140)][1] == {"pdb_00001abc", "pdb_00002abc"}
    assert bins[("GAL", "TYR", 2.9, 165)][0] == 1
    assert (out / "geometry" / "pdb_00002abc.tsv").exists()

    # the cache is used while the Turtle is unchanged ...
    cache = out / "geometry" / "pdb_00002abc.tsv"
    lines = cache.read_text().splitlines()
    cache.write_text("\n".join([lines[0], lines[1]]) + "\n")  # drop the GAL row
    bins, _ = collect(out, jobs=1)
    assert ("GAL", "TYR", 2.9, 165) not in bins
    # ... and read again when the Turtle changes
    st = p2.stat()
    os.utime(p2, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    bins, _ = collect(out, jobs=1)
    assert bins[("GAL", "TYR", 2.9, 165)][0] == 1

    # an entry that is gone takes its cache with it
    p2.unlink()
    bins, _ = collect(out, jobs=1)
    assert not cache.exists()
    assert bins[("BMA", "TRP", 3.5, 140)][1] == {"pdb_00001abc"}

    path, triples, errors = write(out, jobs=1)
    geo = Graph().parse(path)
    assert len(geo) == triples
    node = URIRef("http://glycoinfo.org/gpi/stats/chpi-geometry/BMA/TRP/h3.5/a140")
    assert (node, RDF.type, GPI.CHPiGeometryBin) in geo
    assert int(geo.value(node, GPI.contact_count)) == 2
    assert int(geo.value(node, GPI.entry_count)) == 1
    assert float(geo.value(node, GPI.h_distance_min)) == 3.5
    assert int(geo.value(node, GPI.chpi_angle_min)) == 140


def test_unreadable_entry_does_not_stop(tmp_path):
    p = tmp_path / "turtle" / "pdb_00003abc.ttl.gz"
    p.parent.mkdir(parents=True)
    p.write_bytes(gzip.compress(b"<a> gpi:CHCentroidAngle <b> broken turtle ;;; ."))
    bins, errors = collect(tmp_path, jobs=1)
    assert bins == {}
    assert len(errors) == 1 and errors[0].startswith("pdb_00003abc\t")
