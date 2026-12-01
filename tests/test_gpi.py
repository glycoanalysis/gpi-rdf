import gzip
import shutil
import tarfile
from pathlib import Path

import pytest
from rdflib import Graph, Literal, URIRef

from gpi_rdf.batch import mmcif_path, normalise, read_codes, run_batch, tcarp_codes
from gpi_rdf.cif import conformers, entity_info, pdb_ids
from gpi_rdf.namespaces import CCBY, DCTERMS, GPI, VOID
from gpi_rdf.output import read_manifest

DATA = Path(__file__).parent / "data"


def text(name: str) -> str:
    return gzip.open(DATA / f"{name}.cif.gz", "rt").read()


def load(path: Path) -> Graph:
    return Graph().parse(data=gzip.open(path).read(), format="turtle")


# ----------------------------------------------------------------- helpers
def test_pdb_ids():
    assert pdb_ids("data_1AX1\n#") == ("1AX1", "pdb_00001ax1")
    assert pdb_ids("data_pdb_00001ax1\n#") == ("1AX1", "pdb_00001ax1")


@pytest.mark.parametrize(
    ("raw", "code"),
    [
        ("1AX1", "1ax1"),
        ("1ax1", "1ax1"),
        ("pdb_00001ax1", "1ax1"),
        ("XYZ", None),
        ("", None),
    ],  # fmt: skip
)
def test_normalise(raw, code):
    assert normalise(raw) == code


def test_conformers_altloc_and_models():
    assert [(m, a) for m, a, _ in conformers(text("2ZAA"))] == [(1, "A"), (1, "B")]
    models = [m for m, _, _ in conformers(text("2KR2"))]
    assert models == list(range(1, 21))
    assert len(list(conformers(text("2KR2"), max_models=3))) == 3


def test_entity_info_wurcs():
    info = entity_info(text("1AX1"))
    assert info["2"]["type"] == "branched"
    assert info["2"]["wurcs"].startswith("WURCS=2.0/")


# --------------------------------------------------------------- one entry
@pytest.fixture(scope="module")
def out_1ax1(tmp_path_factory):
    from gpi_rdf.entry import run_entry

    out = tmp_path_factory.mktemp("out")
    row = run_entry(DATA / "1AX1.cif.gz", out)
    return out, row


@pytest.mark.slow
def test_entry_1ax1(out_1ax1):
    out, row = out_1ax1
    assert row["status"] == "ok", row
    assert row["interactions"] > 20
    g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
    ent = URIRef("http://glycoinfo.org/pdb/pdb_00001ax1/gpi/entity/2")
    assert (ent, GPI.about_branch_entry,
            URIRef("http://glycoinfo.org/pdb/pdb_00001ax1/branch_entry/2")) in g  # fmt: skip
    assert (ent, DCTERMS.license, CCBY) in g
    assert {str(o) for o in g.objects(None, GPI.prolif_type)} >= {"CHPi", "VdWContact"}
    figs = list((out / "figures" / "pdb_00001ax1").glob("*.html"))
    assert len(figs) == row["figures"] == 1


@pytest.mark.slow
def test_entry_reproducible(out_1ax1, tmp_path):
    from gpi_rdf.entry import run_entry

    out, _ = out_1ax1
    run_entry(DATA / "1AX1.cif.gz", tmp_path, check=False, figures=False)

    def interactions(p):
        return {
            s for s in load(p).subjects(GPI.prolif_type, None) if "/interaction/" in s
        }

    assert interactions(tmp_path / "turtle" / "pdb_00001ax1.ttl.gz") == interactions(
        out / "turtle" / "pdb_00001ax1.ttl.gz"
    )


@pytest.mark.slow
def test_validate_detects_broken(out_1ax1):
    from gpi_rdf.validate import validate

    out, _ = out_1ax1
    g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
    assert validate(g)[0]
    g.remove((None, DCTERMS.license, None))
    assert not validate(g)[0]


def _renamed_1ax1() -> str:
    """1AX1 with the protein renamed as in many real entries: auth chain X
    (label stays A), ALA24 numbered 23A after ALA23 (insertion code) and the
    first residue numbered -3."""
    lines = text("1AX1").split("\n")
    first = None
    for i, line in enumerate(lines):
        tok = line.split()
        if tok[:1] != ["ATOM"] or len(tok) != 21:
            continue
        first = first or tok[16]
        if tok[16] == first:
            tok[16] = "-3"
        elif tok[16] == "24":
            tok[16], tok[9] = "23", "A"
        tok[18] = "X"
        lines[i] = " ".join(tok)
    return "\n".join(lines)


@pytest.mark.slow
def test_entry_chain_icode_negative(out_1ax1, tmp_path):
    """Same interactions (atom_site ids) as 1AX1 when label != auth chain,
    with insertion codes and with negative residue numbers."""
    from gpi_rdf.entry import run_entry

    out, _ = out_1ax1
    src = tmp_path / "1AX1.cif"
    src.write_text(_renamed_1ax1())
    row = run_entry(src, tmp_path / "out", figures=False)
    assert row["status"] == "ok", row

    def interactions(p):
        return {
            s for s in load(p).subjects(GPI.prolif_type, None) if "/interaction/" in s
        }

    renamed = load(tmp_path / "out" / "turtle" / "pdb_00001ax1.ttl.gz")
    assert interactions(tmp_path / "out" / "turtle" / "pdb_00001ax1.ttl.gz") == (
        interactions(out / "turtle" / "pdb_00001ax1.ttl.gz")
    )
    assert {str(o) for o in renamed.objects(None, GPI.protein_auth_asym_id)} == {"X"}


@pytest.mark.slow
def test_entry_altlocs_and_models(tmp_path):
    from gpi_rdf.entry import run_entry

    row = run_entry(DATA / "2ZAA.cif.gz", tmp_path, figures=False)
    assert row["status"] == "ok", row
    g = load(tmp_path / "turtle" / "pdb_00002zaa.ttl.gz")
    assert {str(o) for o in g.objects(None, GPI.altloc)} == {"A", "B"}

    row = run_entry(DATA / "2KR2.cif.gz", tmp_path, max_models=3, figures=False)
    assert row["status"] == "ok", row
    g = load(tmp_path / "turtle" / "pdb_00002kr2.ttl.gz")
    assert set(g.objects(None, GPI.total_models)) == {Literal(3)}


# ------------------------------------------------------------------- batch
@pytest.fixture
def repository(tmp_path):
    repo = tmp_path / "repository"
    for code in ("1ax1", "2zaa"):
        d = repo / "mmcif" / "divided" / code[1:3]
        d.mkdir(parents=True)
        shutil.copy(DATA / f"{code.upper()}.cif.gz", d / f"{code}.cif.gz")
    (repo / "out" / "turtle").mkdir(parents=True)
    for code in ("1ax1", "2zaa"):  # TCarp found glycans in both
        (repo / "out" / "turtle" / f"{code}.ttl.gz").write_bytes(b"")
    (repo / "added.pdb").write_text("1AX1\n9ZZZ\n")  # 9ZZZ: no glycan (no TCarp)
    (repo / "modified.pdb").write_text("")
    (repo / "obsolete.pdb").write_text("2ZAA\n")
    return repo


def test_repository_helpers(repository):
    assert read_codes(repository / "added.pdb") == ["1ax1", "9zzz"]
    assert tcarp_codes(repository) == {"1ax1", "2zaa"}
    assert mmcif_path(repository, "1ax1").name == "1ax1.cif.gz"
    assert mmcif_path(repository, "9zzz") is None


@pytest.mark.slow
def test_batch_update_pack(repository, tmp_path):
    from gpi_rdf.pack import pack, stats

    out = tmp_path / "gpi"
    # old output of the entry that became obsolete
    (out / "turtle").mkdir(parents=True)
    (out / "turtle" / "pdb_00002zaa.ttl.gz").write_bytes(b"old")
    (out / "figures" / "pdb_00002zaa").mkdir(parents=True)

    counts = run_batch(repository, out, mode="update", jobs=1, timeout=600,
                       extra=["--no-figures"], log=lambda *_: None)  # fmt: skip
    assert counts == {"ok": 1, "removed": 1}
    assert not (out / "turtle" / "pdb_00002zaa.ttl.gz").exists()
    assert not (out / "figures" / "pdb_00002zaa").exists()
    manifest = read_manifest(out)
    assert manifest["pdb_00001ax1"]["status"] == "ok"
    assert len(list((out / "logs").glob("run-*.tsv"))) == 1

    # resume: nothing left to do
    counts = run_batch(repository, out, mode="update", jobs=1, skip_done=True,
                       log=lambda *_: None)  # fmt: skip
    assert counts == {}

    tar = pack(out)
    names = tarfile.open(tar).getnames()
    assert "gpi/turtle/pdb_00001ax1.ttl.gz" in names
    assert {"gpi/gpi.ttl", "gpi/dataset.ttl", "gpi/manifest.tsv"} <= set(names)
    ds = Graph().parse(out / "dataset.ttl")
    s = stats(out)
    assert s["entries"] == 1
    assert (URIRef("http://glycoinfo.org/gpi/dataset"), VOID.triples,
            Literal(s["triples"])) in ds  # fmt: skip


@pytest.mark.slow
def test_batch_failure_is_logged(tmp_path):
    bad = tmp_path / "0bad.cif"
    bad.write_text("data_0BAD\n#\n")
    out = tmp_path / "gpi"
    counts = run_batch(None, out, files=[bad], jobs=1, timeout=120, log=lambda *_: None)
    assert counts == {"failed": 1}
    assert read_manifest(out)["pdb_00000bad"]["status"] == "failed"


def test_local_ccd(tmp_path, monkeypatch):
    import pdbfixer.pdbfixer

    from gpi_rdf.protein import LocalCCDFixer

    def no_network(*_a, **_k):
        raise AssertionError("downloaded from RCSB")

    monkeypatch.setattr(pdbfixer.pdbfixer, "urlopen", no_network)
    (tmp_path / "M").mkdir()
    shutil.copy(DATA / "MSE.cif", tmp_path / "M" / "MSE.cif")
    fixer = LocalCCDFixer.__new__(LocalCCDFixer)  # no structure needed
    fixer._ccdCache = {}
    fixer.ccd_dir = tmp_path
    mse = fixer._downloadCCDDefinition("mse")
    assert any(a.atomName == "SE" for a in mse.atoms)
    assert fixer._downloadCCDDefinition("XYZ") is None


def test_protein_near_and_unminimized(tmp_path, monkeypatch):
    """Only residues near the given coordinates are kept, and above
    MAX_MINIMIZED_ATOMS the added heavy atoms are not minimised."""
    from gpi_rdf import protein as P

    _, _, ctext = next(conformers(text("1AX1")))
    src = tmp_path / "1AX1.cif"
    src.write_text(ctext)
    whole, info = P.protein_with_h(src, tmp_path)
    assert info["minimized"]
    xyz = whole.GetConformer().GetPositions()
    near, _ = P.protein_with_h(src, tmp_path, near=xyz[:1])
    assert 0 < len(near.residues) < len(whole.residues)
    far, _ = P.protein_with_h(src, tmp_path, near=xyz[:1] + 1000)
    assert far is None
    monkeypatch.setattr(P, "MAX_MINIMIZED_ATOMS", -1)
    unmin, info = P.protein_with_h(src, tmp_path)
    assert not info["minimized"]
    assert unmin.GetNumAtoms() == whole.GetNumAtoms()
