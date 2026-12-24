import gzip
import shutil
import tarfile
from pathlib import Path

import pytest
from rdflib import RDF, RDFS, Graph, Literal, URIRef

from gpi_rdf.batch import (
    PruneStopped,
    mmcif_path,
    normalise,
    pid_of,
    prune_codes,
    read_codes,
    run_batch,
    tcarp_codes,
)
from gpi_rdf.cif import (
    conformers,
    crop_polymer,
    entity_info,
    glycan_text,
    label_to_auth_chains,
    pdb_ids,
    polymer_text,
    prolif_safe,
)
from gpi_rdf.namespaces import CCBY, DCTERMS, FOAF, GPI, PROV, SKOS, TCARP, VOID
from gpi_rdf.output import read_manifest, write_manifest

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


def test_entity_info_single_row():
    """A category with one row is written without loop_ (glycan-only 1AGA)."""
    info = entity_info(text("1AGA"))
    assert list(info) == ["1"]
    assert info["1"]["type"] == "branched"
    assert info["1"]["wurcs"].startswith("WURCS=2.0/")


def _without_atom(src: str, comp: str, atom: str) -> str:
    """mmCIF text without the first atom_site row of comp/atom."""
    lines = src.splitlines()
    for i, line in enumerate(lines):
        tok = line.split()
        if line.startswith("HETATM") and tok[5] == comp and tok[3] == atom:
            del lines[i]
            break
    return "\n".join(lines) + "\n"


def test_glycan_text_polymer_and_fragment():
    from prolif.exceptions import FragmentedResidueError
    from prolif.io.glycan import read_glycan_cif

    src = text("1AX1")
    entities = entity_info(src)
    # saccharides of a polymer entity (e.g. an abasic ribose in RNA) are not glycans
    as_polymer = {e: {**v, "type": "polymer"} for e, v in entities.items()}
    with pytest.raises(ValueError, match="glycan"):
        read_glycan_cif(glycan_text(src, as_polymer))
    # a ring carbon missing from the model leaves O4 apart from the residue
    broken = _without_atom(src, "NAG", "C4")
    with pytest.raises(FragmentedResidueError):
        read_glycan_cif(broken)
    glycan, _ = read_glycan_cif(glycan_text(broken, entities))
    full, _ = read_glycan_cif(src)
    assert glycan.GetNumHeavyAtoms() == full.GetNumHeavyAtoms() - 2


_SITE_COLS = (
    "group_PDB id type_symbol label_atom_id label_alt_id label_comp_id "
    "label_asym_id label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y "
    "Cartn_z occupancy B_iso_or_equiv auth_seq_id auth_comp_id auth_asym_id "
    "auth_atom_id pdbx_PDB_model_num"
).split()


def _site(rows: list[tuple]) -> str:
    """Minimal mmCIF text; each row is (group, element, atom, alt, comp, label
    chain, entity, auth number, auth chain, x, y, z)."""
    out = ["data_TEST", "loop_", *(f"_atom_site.{c}" for c in _SITE_COLS)]
    for n, (grp, el, atom, alt, comp, lch, ent, num, ach, x, y, z) in enumerate(rows):
        seq = num if grp == "ATOM" else "."
        out.append(
            f"{grp} {n + 1} {el} {atom} {alt} {comp} {lch} {ent} {seq} ? "
            f"{x:.3f} {y:.3f} {z:.3f} 1.00 20.00 {num} {comp} {ach} {atom} 1"
        )
    return "\n".join([*out, "#"]) + "\n"


def _site_atoms(text: str) -> list[tuple[str, str, str]]:
    """(comp, auth number, atom) of the atom_site rows."""
    return [
        (t[5], t[15], t[3])
        for t in (line.split() for line in text.splitlines())
        if t[:1] in (["ATOM"], ["HETATM"])
    ]


def test_glycan_text_bond_rule_and_lone_atom():
    """Bonds as prolif.io.glycan makes them (covalent radii + 0.45 A: 1.87 A for
    C-O, not 2 A), and a residue reduced to one atom is left out."""
    ents = {"2": {"type": "branched"}, "3": {"type": "non-polymer"}}
    src = _site(
        [
            ("HETATM", "C", "C1", ".", "GLC", "B", "2", 1, "A", 0.0, 0, 0),
            ("HETATM", "C", "C2", ".", "GLC", "B", "2", 1, "A", 1.5, 0, 0),
            ("HETATM", "O", "O2", ".", "GLC", "B", "2", 1, "A", 3.45, 0, 0),  # 1.95 A
            ("HETATM", "O", "O4", ".", "GCU", "C", "3", 2, "A", 9.0, 0, 0),  # alone
        ]
    )
    kept = _site_atoms(glycan_text(src, ents))
    assert kept == [("GLC", "1", "C1"), ("GLC", "1", "C2")]


def test_conformers_atom_fallback_and_overlap():
    """Only O1 has a B position: the B conformer keeps the A atoms of the rest
    (1U0F). FUL 115 (altloc A) and FUC 1115 (altloc B) at the same place: each
    conformer keeps one of them (1OXC)."""
    rows = [
        ("HETATM", "C", "C1", "A", "G6P", "C", "2", 900, "A", 0.0, 0, 0),
        ("HETATM", "C", "C2", "A", "G6P", "C", "2", 900, "A", 1.5, 0, 0),
        ("HETATM", "O", "O1", "A", "G6P", "C", "2", 900, "A", 0.0, 1.4, 0),
        ("HETATM", "O", "O1", "B", "G6P", "C", "2", 900, "A", 0.0, -1.4, 0),
        ("HETATM", "C", "C1", "A", "FUL", "P", "4", 115, "D", 9.0, 0, 0),
        ("HETATM", "C", "C2", "A", "FUL", "P", "4", 115, "D", 10.5, 0, 0),
        ("HETATM", "C", "C1", "B", "FUC", "R", "4", 1115, "D", 9.0, 0, 0),
        ("HETATM", "C", "C2", "B", "FUC", "R", "4", 1115, "D", 10.5, 0, 0),
    ]
    confs = {alt: _site_atoms(t) for _, alt, t in conformers(_site(rows))}
    assert confs["A"] == [
        ("G6P", "900", "C1"), ("G6P", "900", "C2"), ("G6P", "900", "O1"),
        ("FUL", "115", "C1"), ("FUL", "115", "C2"),
    ]  # fmt: skip
    assert confs["B"] == [
        ("G6P", "900", "C1"), ("G6P", "900", "C2"), ("G6P", "900", "O1"),
        ("FUC", "1115", "C1"), ("FUC", "1115", "C2"),
    ]  # fmt: skip
    b_o1 = [ln for ln in next(t for _, a, t in conformers(_site(rows)) if a == "B")
            .splitlines() if " O1 " in ln]  # fmt: skip
    assert len(b_o1) == 1
    assert "-1.400" in b_o1[0]


def test_conformers_shared_atom_of_microheterogeneity():
    """MAV 317 (altloc A) and BEM 317 (altloc B) at one residue number, and O4
    without altloc filed under MAV only (8QMJ). A keeps MAV with O4; B gives O4
    to BEM instead of keeping a MAV of O4 alone, which ProLIF refused ("No
    nearby heavy atoms found in residue MAV1")."""
    rows = [
        ("HETATM", "C", "C1", "A", "MAV", "B", "2", 317, "A", 0.0, 0, 0),
        ("HETATM", "C", "C4", "A", "MAV", "B", "2", 317, "A", 1.5, 0, 0),
        ("HETATM", "O", "O4", ".", "MAV", "B", "2", 317, "A", 2.9, 0, 0),
        ("HETATM", "C", "C1", "B", "BEM", "B", "2", 317, "A", 0.1, 0.3, 0),
        ("HETATM", "C", "C4", "B", "BEM", "B", "2", 317, "A", 1.6, 0.3, 0),
        ("HETATM", "C", "C1", ".", "BEM", "B", "2", 316, "A", 3.5, 1.0, 0),
    ]
    confs = {alt: _site_atoms(t) for _, alt, t in conformers(_site(rows))}
    assert confs["A"] == [
        ("MAV", "317", "C1"), ("MAV", "317", "C4"), ("MAV", "317", "O4"),
        ("BEM", "316", "C1"),
    ]  # fmt: skip
    assert confs["B"] == [
        ("BEM", "317", "O4"), ("BEM", "317", "C1"), ("BEM", "317", "C4"),
        ("BEM", "316", "C1"),
    ]  # fmt: skip
    b_o4 = next(ln.split() for _, a, t in conformers(_site(rows)) if a == "B"
                for ln in t.splitlines() if " O4 " in ln)  # fmt: skip
    assert b_o4[1] == "3"  # the same atom_site id, so the same atom IRI
    assert b_o4[16] == "BEM"  # auth_comp_id too

    # when the sugar of B has its own O4, the shared one is left out of B
    rows.append(("HETATM", "O", "O4", "B", "BEM", "B", "2", 317, "A", 3.0, 0.3, 0))
    confs = {alt: _site_atoms(t) for _, alt, t in conformers(_site(rows))}
    assert confs["B"].count(("BEM", "317", "O4")) == 1
    assert ("MAV", "317", "O4") not in confs["B"]


def test_polymer_text_and_chain_names():
    """PDBFixer gets the polymer atoms only (OpenMM would rename the ligand HSD
    of 1UH3 to HIS and keep it), and chains are renamed label -> auth only when
    OpenMM names them by label_asym_id (the column with more distinct values)."""
    ents = {"1": {"type": "polymer"}, "2": {"type": "branched"},
            "3": {"type": "non-polymer"}}  # fmt: skip
    protein = ("ATOM", "C", "CA", ".", "ALA", "A", "1", 5, "X", 0.0, 0, 0)
    sugar = ("HETATM", "C", "C1", ".", "NAG", "B", "2", 1, "X", 5.0, 0, 0)
    ligand = ("HETATM", "C", "C1", ".", "HSD", "C", "3", 810, "X", 9.0, 0, 0)
    src = _site([protein, sugar, ligand])
    only = polymer_text(src, ents)
    assert _site_atoms(only) == [("ALA", "5", "CA")]
    assert polymer_text(_site([sugar, ligand]), ents) is None
    assert label_to_auth_chains(only) == {}  # one label, one auth: OpenMM uses X
    assert label_to_auth_chains(src) == {"A": "X", "B": "X", "C": "X"}


def test_crop_polymer():
    """Only the residues near the glycan are handed to PDBFixer, whole, and
    only when the structure is big enough for its annealing to be worth it."""
    near = [[0.0, 0.0, 0.0]]
    # residue 1 is at the glycan, residue 2 is far; CB of 1 is outside the
    # cutoff but its residue is kept whole
    rows = [
        ("ATOM", "C", "CA", ".", "ALA", "A", "1", 1, "X", 0.0, 0, 0),
        ("ATOM", "C", "CB", ".", "ALA", "A", "1", 1, "X", 9.0, 0, 0),
        ("ATOM", "C", "CA", ".", "GLY", "A", "1", 2, "X", 50.0, 0, 0),
    ]
    src = _site(rows)
    # small structures are left alone: PDBFixer is quick on them
    assert crop_polymer(src, near, cutoff=5.0) == (src, False)
    text, cropped = crop_polymer(src, near, cutoff=5.0, min_atoms=0)
    assert cropped
    assert _site_atoms(text) == [("ALA", "1", "CA"), ("ALA", "1", "CB")]
    # a residue of another chain with the same number is its own residue
    other = [*rows, ("ATOM", "C", "CA", ".", "SER", "B", "1", 1, "Y", 50.0, 0, 0)]
    text, _ = crop_polymer(_site(other), near, cutoff=5.0, min_atoms=0)
    assert _site_atoms(text) == [("ALA", "1", "CA"), ("ALA", "1", "CB")]
    # nothing to cut, and nothing near: the text is returned as it is
    assert crop_polymer(src, near, cutoff=100.0, min_atoms=0) == (src, False)
    assert crop_polymer(src, [[500.0, 0, 0]], cutoff=5.0, min_atoms=0) == (src, False)


def test_prolif_safe_removes_stereo():
    """Stereo atoms of double bonds are indices of the whole molecule, which
    SplitMolByPDBResidues does not renumber (crash in 1DQB)."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles("C/C=C/C")
    Chem.AssignStereochemistry(mol, force=True)
    assert any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in mol.GetBonds())
    prolif_safe(mol)
    assert all(b.GetStereo() == Chem.BondStereo.STEREONONE for b in mol.GetBonds())
    assert all(len(b.GetStereoAtoms()) == 0 for b in mol.GetBonds())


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
    # one diagram per glycan chain, named after its label_asym_id, and the
    # profile of a chain is depicted by its own diagram
    figs = list((out / "figures" / "pdb_00001ax1").glob("*.html"))
    assert len(figs) == row["figures"] == 2
    assert {f.name for f in figs} == {
        "pdb_00001ax1_model1_altnone_B.html",
        "pdb_00001ax1_model1_altnone_C.html",
    }
    depictions = set(g.objects(None, FOAF.depiction))
    assert len(depictions) == 2
    for prof in g.subjects(RDF.type, GPI.InteractionProfile):
        asym = str(g.value(prof, GPI.label_asym_id))
        assert str(g.value(prof, FOAF.depiction)).endswith(f"_{asym}.html")


@pytest.mark.slow
def test_entry_links_ids_and_labels(out_1ax1):
    """The entry node, the links to TCarp and PDB, and one identifier and one
    English label on every resource GPI mints (DBCLS guidelines 1.2.2, 1.2.3)."""
    out, _ = out_1ax1
    g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
    entry = URIRef("http://glycoinfo.org/pdb/pdb_00001ax1/gpi")
    tcarp = URIRef("http://glycoinfo.org/pdb/pdb_00001ax1")
    ent = URIRef("http://glycoinfo.org/pdb/pdb_00001ax1/gpi/entity/2")
    xref = URIRef("http://identifiers.org/pdb/1AX1")

    assert (entry, RDF.type, GPI.InteractionEntry) in g
    assert (entry, GPI.about_entry, tcarp) in g
    assert (entry, GPI.has_glycan_entity, ent) in g
    assert (ent, DCTERMS.isPartOf, entry) in g
    assert (entry, VOID.inDataset, URIRef("http://glycoinfo.org/gpi/dataset")) in g
    assert (entry, RDFS.seeAlso, xref) in g
    # the wwPDB/RDF entity in TCarp's form, so that it joins TCarp
    assert (ent, GPI.has_entity,
            URIRef("https://rdf.wwpdb.org/pdb/pdb_00001ax1/entity/2")) in g  # fmt: skip

    # TCarp's entry as TCarp describes it: one identifier, the 4-character ID
    # as an alternative label, and the identifiers.org link
    assert (tcarp, RDF.type, TCARP.TCarpEntry) in g
    assert list(g.objects(tcarp, DCTERMS.identifier)) == [Literal("pdb_00001ax1")]
    assert list(g.objects(tcarp, SKOS.altLabel)) == [Literal("1AX1")]
    assert (tcarp, RDFS.seeAlso, xref) in g

    minted = {GPI.InteractionEntry, GPI.GlycanEntity, GPI.InteractionProfile,
              GPI.ResidueInteractionSummary, GPI.InteractionFigure, PROV.Activity}  # fmt: skip
    nodes = {s for c in minted for s in g.subjects(RDF.type, c)}
    nodes |= set(g.subjects(GPI.prolif_type, None))  # interactions and summaries
    assert len(nodes) > 50
    ids = []
    for s in nodes:
        found = list(g.objects(s, DCTERMS.identifier))
        assert len(found) == 1, (s, found)
        ids.append(str(found[0]))
        labels = list(g.objects(s, RDFS.label))
        assert len(labels) == 1 and labels[0].language == "en", (s, labels)
    assert len(ids) == len(set(ids)), "identifiers are unique within the entry"
    for m in g.objects(None, URIRef("http://semanticscience.org/resource/SIO_000216")):
        assert [o.language for o in g.objects(m, RDFS.label)] == ["en"], m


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


@pytest.mark.slow
def test_chpi_ring_on_the_glycan_side(out_1ax1):
    """A CH-pi ring can be the glycan's own aromatic aglycone (p-nitrophenyl
    in 5BRP); its atoms are then partner_glycan_atom, not protein_atom, and
    the shape counts the partner atoms whatever they are."""
    from gpi_rdf.validate import validate

    out, _ = out_1ax1
    g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
    node = next(s for s in g.subjects(RDF.type, GPI.CHPiInteraction))
    ring = list(g.objects(node, GPI.protein_atom))
    assert 5 <= len(ring) <= 6
    # the same ring, as if it were the glycan's
    g.remove((node, RDF.type, GPI.GlycanProteinInteraction))
    g.add((node, RDF.type, GPI.IntraChainInteraction))
    for a in ring:
        g.remove((node, GPI.protein_atom, a))
        g.add((node, GPI.partner_glycan_atom, a))
    ok, report = validate(g)
    assert ok, report
    # still a ring: fewer than five atoms is not
    for a in ring[4:]:
        g.remove((node, GPI.partner_glycan_atom, a))
        g.remove((node, GPI.partner_atom, a))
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
    protein_chains = {
        str(renamed.value(s, GPI.partner_auth_asym_id))
        for s in renamed.subjects(RDF.type, GPI.GlycanProteinInteraction)
    }
    assert protein_chains == {"X"}


@pytest.mark.slow
def test_entry_glycan_only(tmp_path):
    """No protein at all (1AO4): what the glycan does to itself is still an
    entry's worth of data. Before 0.3 this was "no-interaction"."""
    from gpi_rdf.entry import run_entry

    row = run_entry(DATA / "1AO4.cif.gz", tmp_path / "out", figures=False)
    assert row["status"] == "ok", row
    assert row["interactions"] > 0
    g = load(tmp_path / "out" / "turtle" / "pdb_00001ao4.ttl.gz")
    contexts = {
        o
        for s_ in g.subjects(GPI.prolif_type, None)
        for o in g.objects(s_, RDF.type)
        if str(o).startswith(str(GPI)) and "Interaction" in str(o)
    }
    assert contexts, "no context class"
    assert GPI.GlycanProteinInteraction not in contexts
    # every interaction names the other saccharide (a summary has no atoms)
    for s_ in g.subjects(RDF.type, GPI.IntraResidueInteraction):
        if "/interaction/" in s_:
            assert set(g.objects(s_, GPI.partner_glycan_atom))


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
    assert {"gpi/gpi.ttl", "gpi/chpi-geometry.ttl", "gpi/hbond-atoms.ttl",
            "gpi/dataset.ttl", "gpi/manifest.tsv"} <= set(names)  # fmt: skip
    ds = Graph().parse(out / "dataset.ttl")
    s = stats(out)
    assert s["entries"] == 1
    # 1AX1 has CH-pi contacts with protein: the bins are written and counted
    geo = Graph().parse(out / "chpi-geometry.ttl")
    bins = list(geo.subjects(RDF.type, GPI.CHPiGeometryBin))
    assert bins
    assert all(int(geo.value(b, GPI.entry_count)) == 1 for b in bins)
    assert (out / "geometry" / "pdb_00001ax1.tsv").exists()
    # and its hydrogen bonds with protein, per glycan atom
    hb = Graph().parse(out / "hbond-atoms.ttl")
    counts = list(hb.subjects(RDF.type, GPI.HBondAtomCount))
    assert counts
    assert all(str(hb.value(c, GPI.glycan_atom_name)) for c in counts)
    assert (out / "hbond-atoms" / "pdb_00001ax1.tsv").exists()
    assert (URIRef("http://glycoinfo.org/gpi/dataset"), VOID.triples,
            Literal(s["triples"] + len(geo) + len(hb))) in ds  # fmt: skip
    dataset = URIRef("http://glycoinfo.org/gpi/dataset")
    assert list(ds.objects(dataset, DCTERMS.identifier)) == [Literal("gpi")]
    assert [o.language for o in ds.objects(dataset, RDFS.label)] == ["en"]


def test_prune_codes():
    """The entries TCarp no longer has, unless that is so many that TCarp's
    output is more likely missing than the entries gone."""
    manifest = {pid_of(c): {} for c in ("1aaa", "1aab", "1aac")}
    assert prune_codes(manifest, {"1aaa", "1aab", "1aac"}) == []
    assert prune_codes(manifest, {"1aaa", "1aab"}, max_rate=0.5) == ["1aac"]
    with pytest.raises(PruneStopped):  # one of three is over the share
        prune_codes(manifest, {"1aaa", "1aab"})
    with pytest.raises(PruneStopped):  # TCarp has nothing at all
        prune_codes(manifest, set(), max_rate=1.0)
    assert prune_codes({}, set()) == []


def test_batch_update_prune(tmp_path):
    """--prune with --mode update keeps what TCarp has, not only the entries of
    the week, and stops instead of emptying the output when TCarp's is gone."""
    codes = [f"9{i:03d}" for i in range(40)]
    repo = tmp_path / "repo"
    tcarp = repo / "out" / "turtle"
    tcarp.mkdir(parents=True)
    for c in codes[1:]:  # TCarp dropped the first: revised, no glycan any more
        (tcarp / f"{pid_of(c)}.ttl.gz").write_bytes(b"")
    out = tmp_path / "gpi"
    (out / "turtle").mkdir(parents=True)
    for c in codes:
        (out / "turtle" / f"{pid_of(c)}.ttl.gz").write_bytes(b"old")
    write_manifest(out, {pid_of(c): {"pid": pid_of(c), "status": "ok"} for c in codes})
    quiet = {"jobs": 1, "log": lambda *_: None}

    # without --prune a week with nothing added or modified changes nothing
    assert run_batch(repo, out, mode="update", **quiet) == {}
    assert len(list((out / "turtle").iterdir())) == 40

    # with it, the entry TCarp dropped goes, and only that one
    assert run_batch(repo, out, mode="update", prune=True, **quiet) == {"removed": 1}
    assert not (out / "turtle" / f"{pid_of(codes[0])}.ttl.gz").exists()
    assert len(list((out / "turtle").iterdir())) == 39
    assert set(read_manifest(out)) == {pid_of(c) for c in codes[1:]}

    # TCarp's output missing: stop before removing anything
    shutil.rmtree(tcarp)
    tcarp.mkdir()
    with pytest.raises(PruneStopped):
        run_batch(repo, out, mode="update", prune=True, **quiet)
    assert len(list((out / "turtle").iterdir())) == 39
    assert len(read_manifest(out)) == 39


def test_crop_after(tmp_path, monkeypatch):
    """An entry still running after --crop-after is converted again with --crop,
    so only entries that would otherwise be thrown away change."""
    import gpi_rdf.batch as b

    calls, seconds = [], []

    def fake(cif, out, timeout, extra, env):
        calls.append((timeout, list(extra)))
        secs = seconds.pop(0)
        if secs > timeout:
            return {"status": "timeout", "seconds": timeout, "message": "over"}
        return {"status": "ok", "seconds": secs}

    monkeypatch.setattr(b, "_attempt", fake)
    cif = tmp_path / "x.cif"

    seconds[:] = [900, 40]  # too slow whole, quick once cut
    row = b._run_one(cif, tmp_path, 1000, [], crop_after=300)
    assert row["status"] == "ok"
    assert calls == [(300, []), (700, ["--crop"])]
    # the abandoned attempt is paid for, so the manifest says what it cost
    assert row["seconds"] == 340

    # an entry that converts inside the limit is never cut
    calls.clear()
    seconds[:] = [10]
    assert b._run_one(cif, tmp_path, 1000, [], crop_after=300) == {
        "status": "ok",
        "seconds": 10,
    }
    assert calls == [(300, [])]

    # without a limit to react to, or with --crop already asked for, one attempt
    calls.clear()
    seconds[:] = [10, 10, 10]
    b._run_one(cif, tmp_path, 1000, [], crop_after=0)
    b._run_one(cif, tmp_path, 200, [], crop_after=300)
    b._run_one(cif, tmp_path, 1000, ["--crop"], crop_after=300)
    assert calls == [(1000, []), (200, []), (1000, ["--crop"])]


@pytest.mark.slow
def test_batch_failure_is_logged(tmp_path):
    bad = tmp_path / "0bad.cif"
    bad.write_text("data_0BAD\n#\n")
    out = tmp_path / "gpi"
    counts = run_batch(None, out, files=[bad], jobs=1, timeout=120, log=lambda *_: None)
    assert counts == {"failed": 1}
    assert read_manifest(out)["pdb_00000bad"]["status"] == "failed"


def test_batch_repeated_failures_do_not_fail_the_run(tmp_path, monkeypatch):
    """An entry that failed before and fails again is counted as repeated and
    left out of the exit status (2026-12-20: 2 of 2 known failures retried with
    --skip-done failed the whole batch)."""
    from gpi_rdf import batch as b
    from gpi_rdf.cli import batch_status

    status = {"0bad": "failed", "1abc": "ok"}

    def fake_run_one(cif, out, *_a, **_k):
        return {
            "status": status[cif.stem],
            "message": "ValueError: test",
            "seconds": 0.1,
        }

    monkeypatch.setattr(b, "_run_one", fake_run_one)
    monkeypatch.setattr(b, "install_vis", lambda *_: None)
    files = []
    for code in status:
        f = tmp_path / f"{code}.cif"
        f.write_text(f"data_{code.upper()}\n#\n")
        files.append(f)
    out = tmp_path / "gpi"
    quiet = {"jobs": 1, "log": lambda *_: None}

    first = run_batch(None, out, files=files, **quiet)
    assert first == {"failed": 1, "ok": 1}
    assert batch_status(first, 0.2) == 1  # a new failure: half of the run

    again = run_batch(None, out, files=files[:1], **quiet)  # only the failed one
    assert again == {"failed": 1, "repeated": 1}
    assert batch_status(again, 0.2) == 0
    assert read_manifest(out)["pdb_00000bad"]["status"] == "failed"

    # a known failure does not hide a new one
    status["1abc"] = "failed"
    both = run_batch(None, out, files=files, **quiet)
    assert both == {"failed": 2, "repeated": 1}
    assert batch_status(both, 0.2) == 1


def test_vdw_radii_of_metals():
    """VdWContact knows vanadium and the other elements missing from its default
    table (pdb_00001c4g), and keeps the default radii of the others."""
    from prolif.interactions.constants import VDWRADII

    from gpi_rdf.convert import (
        GLYCAN_INTERACTIONS,
        PROTEIN_INTERACTIONS,
        VDW_EXTRA_RADII,
        fingerprint,
    )

    assert "V" not in VDWRADII
    assert VDW_EXTRA_RADII["V"] == 2.42
    assert {"Fe", "Mn", "Co", "Mo", "W"} <= set(VDW_EXTRA_RADII)
    assert not set(VDW_EXTRA_RADII) & set(VDWRADII)

    vdw = fingerprint(PROTEIN_INTERACTIONS).interactions["VdWContact"].__self__
    assert vdw.vdwradii["C"] == VDWRADII["C"]
    assert vdw.vdwradii["O"] == VDWRADII["O"]
    assert vdw._get_radii_sum("V", "O") == 2.42 + VDWRADII["O"]
    # without VdWContact there is nothing to set (ProLIF refuses unknown keys)
    assert "VdWContact" not in fingerprint(GLYCAN_INTERACTIONS).interactions


def test_batch_status():
    from gpi_rdf.cli import batch_status

    assert batch_status({}, 0.2) == 0
    assert batch_status({"removed": 3}, 0.2) == 0
    assert batch_status({"ok": 9, "failed": 1}, 0.2) == 0
    assert batch_status({"ok": 3, "timeout": 1, "invalid": 1}, 0.2) == 1
    assert batch_status({"ok": 1, "failed": 3, "repeated": 3}, 0.2) == 0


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


def test_error_message_keeps_the_boost_detail():
    """RDKit and OpenMM print the useful part after the exception line; the
    message must not be the bare last line (which was always "BOOST:")."""
    from gpi_rdf.batch import error_message

    stderr = (
        "Traceback (most recent call last):\n"
        '  File "/opt/conda/lib/python3.12/site-packages/gpi_rdf/entry.py", line 47\n'
        "    res = convert_entry(\n"
        "RuntimeError: Post-condition Violation\n"
        "\tElement '' not found\n"
        "\tViolation occurred on line 95 in file Code/GraphMol/PeriodicTable.h\n"
        "\tRDKIT: 2026.09.3\n"
        "\tBOOST: \n"
    )
    msg = error_message(stderr)
    assert msg.startswith("RuntimeError: Post-condition Violation")
    assert "Element '' not found" in msg
    assert len(error_message(stderr, limit=20)) == 20
    # no exception line: the tail, not a single line that is only a warning
    warned = "doing things\nsome.py:52: DeprecationWarning: moved\n  warnings.warn(w)\n"
    assert "DeprecationWarning" in error_message(warned)
    assert error_message("   \n\n") == ""


def test_topology_elements_maps_hydrogen_isotopes():
    """A neutron structure deposits deuterium; RDKit has no element D, so the
    elements handed to MDAnalysis must call it hydrogen."""
    from types import SimpleNamespace

    from gpi_rdf.protein import topology_elements

    topology = SimpleNamespace(
        atoms=lambda: [
            SimpleNamespace(element=SimpleNamespace(symbol="C")),
            SimpleNamespace(element=SimpleNamespace(symbol="D")),
            SimpleNamespace(element=SimpleNamespace(symbol="T")),
            SimpleNamespace(element=None),
        ]
    )
    assert topology_elements(topology) == ["C", "H", "H", ""]


def test_figures_are_served_without_a_cdn(tmp_path):
    """The diagrams must not send the reader to unpkg.com: the two vis-network
    files are copied in beside them and the URLs point at that copy."""
    from gpi_rdf.figures import CDN_FILES, install, localise

    js, css = CDN_FILES
    html = f'<script src="{js}"></script><link href="{css}">'
    out = localise(html)
    assert "unpkg.com" not in out
    assert "../vis/vis-network.min.js" in out
    assert "../vis/vis-network.min.css" in out

    figures = tmp_path / "figures"
    (figures / "pdb_00001ax1").mkdir(parents=True)
    install(figures)
    for name in CDN_FILES.values():
        served = figures / "vis" / name
        assert served.is_file() and served.stat().st_size > 1000
    install(figures)  # idempotent


class TestInteractionContext:
    """Every interaction carries a type class and a context class, and the
    context has to agree with the records of the two sides."""

    CONTEXTS = (
        GPI.GlycanProteinInteraction,
        GPI.GlycanMetalInteraction,
        GPI.IntraResidueInteraction,
        GPI.IntraChainInteraction,
        GPI.AdjacentResidueInteraction,
        GPI.InterChainInteraction,
    )

    def contexts_of(self, g, node):
        return {o for o in g.objects(node, RDF.type) if o in self.CONTEXTS}

    def test_every_interaction_has_exactly_one_context(self, out_1ax1):
        out, _ = out_1ax1
        g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
        nodes = [s for s in g.subjects(GPI.prolif_type, None) if "/interaction/" in s]
        assert nodes
        for node in nodes:
            found = self.contexts_of(g, node)
            # AdjacentResidueInteraction is a subclass of IntraChainInteraction
            # but only the leaf is asserted
            assert len(found) == 1, (node, found)

    def test_context_matches_the_two_sides(self, out_1ax1):
        """The class is not taken on trust: an intra-residue interaction has the
        same residue on both sides, an inter-chain one two different chains."""
        out, _ = out_1ax1
        g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
        for node in g.subjects(GPI.prolif_type, None):
            ctx = self.contexts_of(g, node)
            if not ctx:
                continue
            # holds for the interaction and for the residue summary alike
            (ctx,) = ctx
            gch = g.value(node, GPI.glycan_auth_asym_id)
            pch = g.value(node, GPI.partner_auth_asym_id)
            gnum = g.value(node, GPI.glycan_auth_seq_id)
            pnum = g.value(node, GPI.partner_auth_seq_id)
            if ctx == GPI.IntraResidueInteraction:
                assert (gch, gnum) == (pch, pnum)
            elif ctx in (GPI.IntraChainInteraction, GPI.AdjacentResidueInteraction):
                assert (gch, gnum) != (pch, pnum)

    def test_the_partner_is_named_twice(self, out_1ax1):
        """Once generically and once by what it is, so that a query can ask
        either way without a reasoner."""
        out, _ = out_1ax1
        g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
        specific = (GPI.protein_atom, GPI.metal_atom, GPI.partner_glycan_atom)
        for node in g.subjects(GPI.prolif_type, None):
            if "/interaction/" not in node or not self.contexts_of(g, node):
                continue
            generic = set(g.objects(node, GPI.partner_atom))
            assert generic
            named = {o for p in specific for o in g.objects(node, p)}
            assert named == generic, node

    def test_a_glycan_pair_is_written_once(self, out_1ax1):
        """ProLIF is handed the glycan as both sides, so it sees every pair
        twice -- as a donor from one side and an acceptor from the other."""
        out, _ = out_1ax1
        g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
        seen = set()
        for node in g.subjects(RDF.type, GPI.AdjacentResidueInteraction):
            if "/interaction/" not in node:
                continue
            atoms = frozenset(
                str(o)
                for p in (GPI.glycan_atom, GPI.partner_atom)
                for o in g.objects(node, p)
            )
            assert atoms not in seen, f"{node} repeats {atoms}"
            seen.add(atoms)

    def test_glycan_contacts_are_left_out_by_default(self, out_1ax1):
        """Between saccharides, van der Waals contacts trace the covalent shape
        rather than say anything about it, and swamp everything else."""
        out, _ = out_1ax1
        g = load(out / "turtle" / "pdb_00001ax1.ttl.gz")
        for node in g.subjects(RDF.type, GPI.VanDerWaalsContact):
            assert self.contexts_of(g, node) <= {
                GPI.GlycanProteinInteraction,
                GPI.GlycanMetalInteraction,
            }, node


def test_glycan_self_ifp_drops_bonded_pairs_and_mirrors():
    from gpi_rdf.convert import glycan_self_ifp

    def meta(lig, prot):
        return {"parent_indices": {"ligand": lig, "protein": prot}}

    ifp = {
        ("A", "B"): {
            "HBDonor": [
                meta((1,), (9,)),  # kept: 1 < 9 and not bonded
                meta((9,), (1,)),  # the same pair mirrored
                meta((2,), (3,)),  # bonded to each other
            ]
        },
        ("B", "A"): {"HBDonor": [meta((9,), (1,))]},
    }
    out = glycan_self_ifp(ifp, {(2, 3), (3, 2)})
    assert list(out) == [("A", "B")]
    assert out["A", "B"]["HBDonor"] == [meta((1,), (9,))]
