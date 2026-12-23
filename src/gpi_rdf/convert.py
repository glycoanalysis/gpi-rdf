"""Typed glycan-protein interactions of one mmCIF entry as RDF (GPI).

- one gpi:InteractionProfile per glycan copy (entity + label_asym_id) x model
  x altloc; the interactions hang from it
- per glycan entity: gpi:GlycanEntity with WURCS and residue-level summaries
  with frequencies over models and conformers (NMR ensembles, altlocs)
- one gpi:InteractionEntry per PDB entry (http://glycoinfo.org/pdb/pdb_00001ax1/gpi)
  that the glycan entities belong to, linked to TCarp's entry
- IRIs use the extended PDB ID as TCarp does
  (http://glycoinfo.org/pdb/pdb_00001ax1/gpi/...)
- links into wwPDB/RDF categories use TCarp's form, also with the extended ID:
  atom_site https://rdf.wwpdb.org/pdb/{pid}/atom_site/{id}, entity
  https://rdf.wwpdb.org/pdb/{pid}/entity/{id}. wwPDB/RDF itself writes the
  4-character ID (…/pdb/1AX1/entity/1); GPI follows TCarp so that the two join,
  and changes together with TCarp if TCarp changes.
- every resource GPI mints has one dcterms:identifier and an English rdfs:label
  (DBCLS RDFizing guidelines 1.2.2, 1.2.3)
"""

from __future__ import annotations

import datetime as dt
import json
import tempfile
import urllib.parse
import warnings
from dataclasses import dataclass, field
from decimal import Decimal
from pathlib import Path

import prolif as plf
from prolif.exceptions import FragmentedResidueError
from prolif.interactions.constants import CSD_VDWRADII, VDWRADII
from prolif.io.glycan import _read_text, read_glycan_cif
from rdflib import RDF, RDFS, XSD, Graph, Literal, URIRef
from rdkit import Chem, RDLogger

from . import __version__
from .cif import (
    RESNUM_PROP,
    atom_key,
    atom_site_index,
    conformers,
    crop_polymer,
    entity_info,
    glycan_text,
    ions_molecule,
    pdb_ids,
    polymer_text,
    revision_date,
)
from .figures import localise_file
from .namespaces import (
    CC,
    CCBY,
    DATASET,
    DCTERMS,
    FOAF,
    GLYCAN,
    GPI,
    OBO,
    PAV,
    PROV,
    SIO,
    SKOS,
    TCARP,
    VOID,
    bind,
)
from .protein import protein_with_h

RDLogger.DisableLog("rdApp.*")
warnings.filterwarnings("ignore")
# A residue whose atoms are not all connected (an alternate conformer split over
# two Residue objects, a break in the deposited model) made ProLIF raise and
# took the whole entry with it. Warn instead: the rest of the entry is sound,
# and the interactions of the fragment that is kept are still the deposited ones.
FragmentedResidueError.on_error = "warn"

ANGSTROM, DEGREE = OBO.UO_0000019, OBO.UO_0000185
SOFTWARE = URIRef("https://github.com/glycoanalysis/gpi-rdf")
PROLIF = URIRef("https://github.com/glycoanalysis/ProLIF")
DEFAULT_FIGURE_BASE = "https://public.glyconavi.org/gpi/figures"


def dec(value: float, ndigits: int) -> Literal:
    """xsd:decimal literal (a Decimal value, so that it validates in memory)."""
    return Literal(Decimal(str(round(float(value), ndigits))), datatype=XSD.decimal)


class CHPiRing(plf.interactions.CHPi):
    """CH-pi restricted to sugar ring C-H (no exocyclic CH2 / methyl)."""

    def __init__(self, **kwargs):
        super().__init__(ch="[#6X4;R]-[#1]", **kwargs)


# every ProLIF interaction that is meaningful with the glycan as the ligand.
# WaterBridge is left out: it needs waters with oriented hydrogens.
PROTEIN_INTERACTIONS = [
    "CHPi",
    "CHPiRing",
    "HBDonor",
    "HBAcceptor",
    "ImplicitHBDonor",
    "ImplicitHBAcceptor",
    "Anionic",
    "Cationic",
    "Hydrophobic",
    "FaceToFace",
    "EdgeToFace",
    "CationPi",
    "PiCation",
    "XBDonor",
    "XBAcceptor",
    "VdWContact",
]
ION_INTERACTIONS = ["MetalAcceptor"]  # the glycan chelates a metal ion
# VdWContact's default radii (the "mdanalysis" preset) have 54 elements and no
# vanadium, iron, manganese, cobalt and other transition metals, so a glycan
# near one of them stopped the whole entry ("van der Waals radius for atom 'V'
# not found", pdb_00001c4g). The elements it lacks are taken from the CSD table
# (Alvarez 2013), which ProLIF's implicit hydrogen bonds already use; the radii
# of the elements it has, C, N and O among them, stay as they were.
VDW_EXTRA_RADII = {el: r for el, r in CSD_VDWRADII.items() if el not in VDWRADII}


def fingerprint(interactions: list[str], **kwargs) -> plf.Fingerprint:
    """A ProLIF fingerprint, with the missing van der Waals radii filled in."""
    if "VdWContact" in interactions:
        kwargs["parameters"] = {"VdWContact": {"vdwradii": VDW_EXTRA_RADII}}
    return plf.Fingerprint(interactions, count=True, **kwargs)


# Between saccharides, and inside one residue. VdWContact and Hydrophobic are
# left out on purpose: a glycan is densely packed, so nearly every pair of its
# atoms that is not bonded is still within van der Waals range, and those
# contacts trace the covalent shape rather than say anything about it. On 1AX1
# (201 atoms) they are 222 of the 228 residue-to-residue hits, and 700 of 706
# once a residue is compared with itself. --glycan-contacts turns them on.
GLYCAN_INTERACTIONS = [
    i for i in PROTEIN_INTERACTIONS if i not in {"VdWContact", "Hydrophobic"}
]

# Second class of every interaction: what the two partners are. The leaf is
# decided from the atom_site records of the two sides, so it can be checked
# against the data rather than taken on trust (see gpi-shapes.ttl).
CONTEXT_PROTEIN = GPI.GlycanProteinInteraction
CONTEXT_METAL = GPI.GlycanMetalInteraction


def glycan_context(ls: dict, ps: dict, links: set) -> URIRef:
    """The context class of an interaction between two saccharide records."""
    lres = (ls["auth"][0], ls["auth"][1], ls["icode"])
    pres = (ps["auth"][0], ps["auth"][1], ps["icode"])
    if lres == pres:
        return GPI.IntraResidueInteraction
    if ls["label_asym_id"] != ps["label_asym_id"]:
        return GPI.InterChainInteraction
    if frozenset((lres, pres)) in links:
        return GPI.AdjacentResidueInteraction
    return GPI.IntraChainInteraction


# ProLIF class -> (gpi class, glycan role, IRI slug)
TYPES = {
    "CHPi": (GPI.CHPiInteraction, GPI.CH, "chpi"),
    "CHPiRing": (GPI.CHPiInteraction, GPI.CH, "chpi-ring"),
    "HBDonor": (GPI.HydrogenBond, GPI.Donor, "hbond-donor"),
    "HBAcceptor": (GPI.HydrogenBond, GPI.Acceptor, "hbond-acceptor"),
    "ImplicitHBDonor": (GPI.HydrogenBond, GPI.Donor, "hbond-implicit-donor"),
    "ImplicitHBAcceptor": (GPI.HydrogenBond, GPI.Acceptor, "hbond-implicit-acceptor"),
    "Cationic": (GPI.SaltBridge, GPI.Cation, "saltbridge-cation"),
    "Anionic": (GPI.SaltBridge, GPI.Anion, "saltbridge-anion"),
    "Hydrophobic": (GPI.HydrophobicContact, None, "hydrophobic"),
    "FaceToFace": (GPI.FaceToFacePiStacking, GPI.Ring, "pistack-ff"),
    "EdgeToFace": (GPI.EdgeToFacePiStacking, GPI.Ring, "pistack-ef"),
    "CationPi": (GPI.CationPiInteraction, GPI.Cation, "cationpi"),
    "PiCation": (GPI.CationPiInteraction, GPI.Ring, "pication"),
    "XBDonor": (GPI.HalogenBond, GPI.Donor, "xbond-donor"),
    "XBAcceptor": (GPI.HalogenBond, GPI.Acceptor, "xbond-acceptor"),
    "VdWContact": (GPI.VanDerWaalsContact, None, "vdw"),
    "MetalAcceptor": (GPI.MetalCoordination, GPI.Acceptor, "metal"),
}
# What the OTHER side does, for the types where it is not the same as the
# glycan's. Written when both sides are saccharide, where one role cannot say
# which residue is the donor and which the acceptor.
PARTNER_ROLES = {
    "CHPi": GPI.Ring,
    "CHPiRing": GPI.Ring,
    "HBDonor": GPI.Acceptor,
    "HBAcceptor": GPI.Donor,
    "ImplicitHBDonor": GPI.Acceptor,
    "ImplicitHBAcceptor": GPI.Donor,
    "Cationic": GPI.Anion,
    "Anionic": GPI.Cation,
    "FaceToFace": GPI.Ring,
    "EdgeToFace": GPI.Ring,
    "CationPi": GPI.Ring,
    "PiCation": GPI.Cation,
    "XBDonor": GPI.Acceptor,
    "XBAcceptor": GPI.Donor,
}
# ProLIF metadata key -> (gpi measurement class, unit)
MEASUREMENTS = {
    "distance": (GPI.InteratomicDistance, ANGSTROM),
    "h_distance": (GPI.HydrogenCentroidDistance, ANGSTROM),
    "chpi_angle": (GPI.CHCentroidAngle, DEGREE),
    "normal_angle": (GPI.RingNormalAngle, DEGREE),
    "plane_angle": (GPI.RingPlaneAngle, DEGREE),
    "DHA_angle": (GPI.DHAAngle, DEGREE),
    "angle": (GPI.InteractionAngle, DEGREE),
}
MEASUREMENT_LABELS = {
    "distance": "interatomic distance",
    "h_distance": "hydrogen to ring centroid distance",
    "chpi_angle": "C-H...centroid angle",
    "normal_angle": "ring normal offset angle",
    "plane_angle": "angle between ring planes",
    "DHA_angle": "donor-H...acceptor angle",
    "angle": "other interaction angle",
}
FIGURE_EXCLUDE = {"VdWContact", "CHPiRing", "HBDonor", "HBAcceptor"}
# One diagram per glycan chain (connected component), not one per conformer.
# The 2D layout (RDKit GenerateDepictionMatching3DStructure) costs far more than
# linearly in the size of the molecule: the whole glycan of 21NR (19,988 atoms,
# 964 residues) and 21NS (14,751, 783) did not lay out in 1800 s, although their
# interactions take 15 s and 7 s. Both are many separate chains -- 52 and 27 --
# and the largest single chain is 979 atoms (47 residues), the size of an
# ordinary entry (the largest glycan in a sample of 60 was 904 atoms). Drawing
# each chain on its own is also what the reader wants, and it matches the
# InteractionProfile, which is already per (entity, asym chain).
#
# A single chain that is still enormous (a long polysaccharide) would bring the
# cost back, so this remains as a backstop: over this many atoms a chain keeps
# its interactions and gets no diagram.
MAX_FIGURE_ATOMS = 2000


def drop_attached(ifp: dict, attachments, protein: plf.Molecule) -> dict:
    """Remove interactions between a glycan residue and the protein residue it
    is covalently attached to (prolif.io.glycan.drop_attachment_interactions,
    but with the atom_site residue number that prolif_safe may have changed)."""

    def key(r) -> tuple[str, int, str]:
        return (r.name, r.number, r.chain)

    pairs = {(key(a.glycan_residue), key(a.protein_residue)) for a in attachments}
    keep = {}
    for (lres, pres), v in ifp.items():
        atom = protein.residues[pres].GetAtomWithIdx(0)
        num = atom.GetIntProp(RESNUM_PROP) if atom.HasProp(RESNUM_PROP) else pres.number
        if (key(lres), (pres.name, num, pres.chain)) not in pairs:
            keep[lres, pres] = v
    return type(ifp)(keep)


def bonded_atom_pairs(glycan: plf.Molecule) -> set[tuple[int, int]]:
    """Both orderings of every covalently bonded pair of atoms of the glycan."""
    pairs = set()
    for bond in glycan.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        pairs |= {(i, j), (j, i)}
    return pairs


def linked_residues(glycan: plf.Molecule, index: dict) -> set[frozenset]:
    """Pairs of glycan residues joined by a bond -- the glycosidic linkages.

    Keyed by the atom_site residue, like everything else written out, rather
    than by the ProLIF residue id, whose numbering prolif_safe may have changed.
    """
    links = set()
    for bond in glycan.GetBonds():
        a = index.get(atom_key(glycan, bond.GetBeginAtomIdx()))
        b = index.get(atom_key(glycan, bond.GetEndAtomIdx()))
        if a and b:
            ra = (a["auth"][0], a["auth"][1], a["icode"])
            rb = (b["auth"][0], b["auth"][1], b["icode"])
            if ra != rb:
                links.add(frozenset((ra, rb)))
    return links


def glycan_self_ifp(ifp: dict, bonded: set[tuple[int, int]]) -> dict:
    """The glycan's interactions with itself, each one kept once.

    ProLIF is handed the glycan as both sides, so it walks every ordered pair of
    residues and every ordered pair of atoms within one: a hydrogen bond comes
    back twice, as a donor from one side and an acceptor from the other. Keeping
    the direction whose glycan atom has the lower index keeps one record of each
    with the role it has in that direction.

    An interaction whose two atoms are bonded to each other is the covalent
    structure, not an interaction across it, and is dropped -- the glycosidic
    bond between two residues. (Within one residue ProLIF has already dropped
    everything closer than three bonds.)
    """
    keep = {}
    for residues, interactions in ifp.items():
        kept = {}
        for name, hits in interactions.items():
            here = [
                meta
                for meta in hits
                if min(meta["parent_indices"]["ligand"])
                < min(meta["parent_indices"]["protein"])
                and not any(
                    (i, j) in bonded
                    for i in meta["parent_indices"]["ligand"]
                    for j in meta["parent_indices"]["protein"]
                )
            ]
            if here:
                kept[name] = here
        if kept:
            keep[residues] = kept
    return type(ifp)(keep)


@dataclass
class EntryResult:
    short: str
    pid: str
    graph: Graph
    figdir: Path  # temporary directory with the figures of the entry
    interactions: int = 0
    summaries: int = 0
    conformers: int = 0
    revision_date: str | None = None
    figures: list[str] = field(default_factory=list)
    figures_skipped: int = 0  # conformers whose glycan is over MAX_FIGURE_ATOMS

    @property
    def empty(self) -> bool:
        return self.interactions == 0


def chain_figures(glycan: plf.Molecule, fig_ifp: dict, index: dict):
    """Yield (chain atom indices, chain molecule, that chain's interactions).

    The glycan of an entry is every branched entity of the conformer in one
    molecule; its connected components are the individual glycan chains. The
    diagram of a chain has to be drawn from a molecule holding only that chain,
    because the layout cost is what makes a whole large glycan impossible, and
    ProLIF numbers the diagram's nodes by the atom index of the molecule it is
    given -- so the ligand atom indices of the interactions are renumbered to
    the chain. Chains with no interaction to draw are left out.
    """
    fragments = Chem.GetMolFrags(glycan)
    mols = Chem.GetMolFrags(glycan, asMols=True, sanitizeFrags=False)
    for atoms, mol in zip(fragments, mols, strict=True):
        renumber = {old: new for new, old in enumerate(atoms)}
        chain_ifp: dict = {}
        for residues, interactions in fig_ifp.items():
            kept = {}
            for name, hits in interactions.items():
                here = [
                    {
                        **meta,
                        "parent_indices": {
                            **meta["parent_indices"],
                            "ligand": tuple(
                                renumber[i] for i in meta["parent_indices"]["ligand"]
                            ),
                        },
                    }  # fmt: skip
                    for meta in hits
                    if all(i in renumber for i in meta["parent_indices"]["ligand"])
                ]
                if here:
                    kept[name] = here
            if kept:
                chain_ifp[residues] = kept
        if chain_ifp:
            yield atoms, mol, chain_ifp


def chain_of(glycan: plf.Molecule, atoms, index: dict):
    """(entity_id, label_asym_id) of a glycan chain, from the first of its atoms
    that is in the deposited model (None for a chain of added atoms only)."""
    for i in atoms:
        info = index.get(atom_key(glycan, i))
        if info:
            return info["entity_id"], info["label_asym_id"]
    return None


def convert_entry(  # noqa: PLR0912, PLR0915
    cif: Path | str,
    workdir: Path,
    *,
    figure_base: str = DEFAULT_FIGURE_BASE,
    max_models: int | None = None,
    prolif_version: str = "unknown",
    figures: bool = True,
    glycan_glycan: bool = True,
    glycan_contacts: bool = False,
    crop: bool = False,
) -> EntryResult:
    """Compute the GPI graph of one mmCIF entry. Figures are written to
    ``workdir/figures``; ``workdir`` also holds the temporary receptor files."""
    text = _read_text(Path(cif))
    short, pid = pdb_ids(text)
    entities = entity_info(text)
    rev = revision_date(text)
    figdir = workdir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)

    g = Graph()
    bind(g)
    root = f"http://glycoinfo.org/pdb/{pid}/gpi"
    tcarp_entry = URIRef(f"http://glycoinfo.org/pdb/{pid}")
    activity = URIRef(f"{root}/activity")
    now = dt.datetime.now(dt.timezone.utc).replace(microsecond=0)
    g.add((activity, RDF.type, PROV.Activity))
    g.add((activity, DCTERMS.identifier, Literal(f"{pid}.gpi.activity")))
    g.add((activity, RDFS.label, Literal(f"GPI calculation for {pid}", lang="en")))
    g.add((activity, PROV.wasAssociatedWith, SOFTWARE))
    g.add((activity, PROV.startedAtTime, Literal(now, datatype=XSD.dateTime)))
    g.add((activity, PROV.used, URIRef(f"https://files.rcsb.org/download/{short}.cif")))
    params = {
        "interactions": PROTEIN_INTERACTIONS + ION_INTERACTIONS,
        "CHPiRing": {"ch": "[#6X4;R]-[#1]"},
        "attachment_contacts": "dropped",
        "protein_hydrogens": "PDBFixer pH 7.0",
    }
    if rev:
        g.add((activity, GPI.mmcif_revision_date, Literal(rev, datatype=XSD.date)))
    g.add((SOFTWARE, RDF.type, PROV.SoftwareAgent))
    g.add((SOFTWARE, RDFS.label, Literal("glycoanalysis/gpi-rdf")))
    g.add((SOFTWARE, PAV.version, Literal(__version__)))
    g.add((activity, PROV.used, PROLIF))
    g.add((PROLIF, RDF.type, PROV.SoftwareAgent))
    g.add((PROLIF, RDFS.label, Literal("glycoanalysis/ProLIF")))
    g.add((PROLIF, PAV.version, Literal(prolif_version)))

    # identifiers.org takes the 4-character PDB ID only (pdb_0000xxxx is a 404)
    pdb_xref = (
        URIRef(f"http://identifiers.org/pdb/{short}") if len(short) == 4 else None
    )
    # the entry: what the glycan entities of this PDB entry belong to
    entry = URIRef(root)
    g.add((entry, RDF.type, GPI.InteractionEntry))
    g.add((entry, DCTERMS.identifier, Literal(f"{pid}.gpi")))
    g.add((entry, RDFS.label, Literal(f"GPI interactions of {pid}", lang="en")))
    g.add((entry, GPI.about_entry, tcarp_entry))
    g.add((entry, VOID.inDataset, DATASET))
    g.add((entry, PROV.wasGeneratedBy, activity))
    g.add((entry, DCTERMS.license, CCBY))
    # TCarp's entry, as TCarp describes it, so that GPI loaded on its own can
    # still be found by PDB ID and joins TCarp when both are loaded
    g.add((tcarp_entry, RDF.type, TCARP.TCarpEntry))
    g.add((tcarp_entry, DCTERMS.identifier, Literal(pid)))
    if pdb_xref is not None:
        g.add((entry, RDFS.seeAlso, pdb_xref))
        g.add((tcarp_entry, SKOS.altLabel, Literal(short)))
        g.add((tcarp_entry, RDFS.seeAlso, pdb_xref))

    def atom(info: dict) -> URIRef:
        iri = URIRef(f"https://rdf.wwpdb.org/pdb/{pid}/atom_site/{info['id']}")
        if (iri, DCTERMS.identifier, None) not in g:
            g.add((iri, DCTERMS.identifier, Literal(info["id"])))
            label = (
                f"{info['comp_id']} {info['label_asym_id']} "
                f"{info['auth'][1]} {info['atom']}"
            )
            g.add((iri, RDFS.label, Literal(label)))
        return iri

    def measure(node: URIRef, key: str, value: float) -> None:
        cls, unit = MEASUREMENTS[key]
        m = URIRef(f"{node}/{key}")
        g.add((node, SIO.SIO_000216, m))
        g.add((m, RDF.type, cls))
        g.add((m, RDFS.label, Literal(MEASUREMENT_LABELS[key], lang="en")))
        g.add((m, SIO.SIO_000300, dec(float(value), 3)))
        g.add((m, SIO.SIO_000221, unit))

    def entity_node(eid: str) -> URIRef:
        node = URIRef(f"{root}/entity/{eid}")
        if (node, RDF.type, None) in g:
            return node
        info = entities.get(eid, {})
        g.add((node, RDF.type, GPI.GlycanEntity))
        g.add((node, RDFS.label, Literal(f"{pid} entity {eid}", lang="en")))
        g.add((node, DCTERMS.identifier, Literal(f"{pid}.entity.{eid}")))
        g.add((node, DCTERMS.isPartOf, entry))
        g.add((entry, GPI.has_glycan_entity, node))
        g.add((node, GPI.has_entity, URIRef(f"https://rdf.wwpdb.org/pdb/{pid}/entity/{eid}")))  # fmt: skip
        g.add((node, GPI.entity_type, Literal(info.get("type", ""))))
        g.add((node, GPI.about_entry, tcarp_entry))
        if info.get("type") == "branched":
            g.add((node, GPI.about_branch_entry, URIRef(f"http://glycoinfo.org/pdb/{pid}/branch_entry/{eid}")))  # fmt: skip
        if info.get("wurcs"):
            w = info["wurcs"]
            g.add((node, GPI.wwpdb_wurcs, Literal(w)))
            saccharide = "http://glyconavi.org/saccharide/" + urllib.parse.quote(
                w, safe=""
            )
            g.add((node, GLYCAN.has_glycan, URIRef(saccharide)))
        if pdb_xref is not None:
            g.add((node, RDFS.seeAlso, pdb_xref))
        g.add((node, DCTERMS.license, CCBY))
        g.add((node, PROV.wasGeneratedBy, activity))
        return node

    result = EntryResult(
        short=short, pid=pid, graph=g, figdir=figdir, revision_date=rev
    )
    agg: dict = {}
    copies: dict = {}  # (eid, asym) -> set of (model, alt)
    added, unminimized = 0, False  # PDBFixer heavy atoms (see protein.py)
    any_cropped = False  # the protein was cut down to the glycan's neighbourhood
    for model, alt, ctext in conformers(text, max_models):
        index = atom_site_index(ctext)
        try:
            glycan, attachments = read_glycan_cif(glycan_text(ctext, entities))
        except ValueError:
            continue  # no saccharide in this conformer
        result.conformers += 1
        ptext = polymer_text(ctext, entities)
        if ptext is None:  # glycan-only entry
            protein, fixed = None, {"added_heavy_atoms": 0, "minimized": True}
        else:
            # Cut the protein down to the glycan's neighbourhood before PDBFixer
            # repairs it: its annealing covers the whole structure, so on a
            # large model it would spend the time on atoms that are thrown away
            # again below (see cif.crop_polymer).
            positions = glycan.GetConformer().GetPositions()
            ptext, cropped = crop_polymer(ptext, positions) if crop else (ptext, False)
            any_cropped = any_cropped or cropped
            with tempfile.TemporaryDirectory(dir=workdir) as tmp:
                cif_path = Path(tmp) / f"{pid}_m{model}_{alt or 'none'}.cif"
                cif_path.write_text(ptext)
                protein, fixed = protein_with_h(
                    cif_path, Path(tmp), near=positions, cropped=cropped
                )
        added = max(added, fixed["added_heavy_atoms"])
        unminimized = unminimized or not fixed["minimized"]
        fp = fingerprint(PROTEIN_INTERACTIONS)
        results = []
        ifp = {}
        if protein is not None:  # None: no protein residue near the glycan
            ifp = drop_attached(
                fp.generate(glycan, protein, metadata=True), attachments, protein
            )
            results.append((ifp, protein, "protein"))
        ions = ions_molecule(index)
        if ions is not None:
            ion_fp = fingerprint(ION_INTERACTIONS)
            results.append(
                (ion_fp.generate(glycan, ions, metadata=True), ions, "metal")
            )
        if glycan_glycan:
            # the glycan as both sides, with a residue allowed to meet itself
            self_fp = fingerprint(
                GLYCAN_INTERACTIONS if not glycan_contacts else PROTEIN_INTERACTIONS,
                ignore=lambda _lres, _pres: False,
            )
            results.append(
                (
                    glycan_self_ifp(
                        self_fp.generate(glycan, glycan, metadata=True),
                        bonded_atom_pairs(glycan),
                    ),
                    glycan,
                    "glycan",
                )
            )
        links = linked_residues(glycan, index)
        for res in glycan.residues.values():
            info = index.get(atom_key(res, 0))
            if info:
                copies.setdefault((info["entity_id"], info["label_asym_id"]), set()).add((model, alt))  # fmt: skip

        figs: dict = {}  # (entity_id, label_asym_id) -> figure of that chain
        if figures:
            fig_ifp = {
                k: {n: h for n, h in v.items() if n not in FIGURE_EXCLUDE}
                for k, v in ifp.items()
            }
            fig_ifp = {k: v for k, v in fig_ifp.items() if v}
            for atoms, chain, chain_ifp in chain_figures(glycan, fig_ifp, index):
                key = chain_of(glycan, atoms, index)
                if key is None or key in figs:
                    continue  # added atoms only, or a chain already drawn
                if chain.GetNumAtoms() > MAX_FIGURE_ATOMS:
                    result.figures_skipped += 1
                    continue
                eid, asym = key
                fp.ifp = {0: chain_ifp}
                fname = f"{pid}_model{model}_alt{alt or 'none'}_{asym}.html"
                fp.plot_lignetwork(plf.Molecule(chain), kind="frame", frame=0).save(
                    str(figdir / fname)
                )
                localise_file(figdir / fname)  # vis-network from beside it
                result.figures.append(fname)
                fig = URIRef(f"{figure_base}/{pid}/{fname}")
                figs[key] = fig
                g.add((fig, RDF.type, GPI.InteractionFigure))
                g.add((fig, DCTERMS.identifier, Literal(fname.removesuffix(".html"))))
                g.add((fig, DCTERMS["format"], Literal("text/html")))
                g.add((fig, DCTERMS.license, CCBY))
                g.add((fig, RDFS.label, Literal(f"{pid} entity {eid} asym {asym} model {model} altloc {alt or 'none'}: 2D interaction diagram", lang="en")))  # fmt: skip

        profiles: dict = {}
        for res_ifp, prot_mol, context_kind in results:
            for (lres, pres), data in res_ifp.items():
                for name, hits in data.items():
                    cls, role, slug = TYPES[name]
                    for meta in hits:
                        lig = sorted(i for i in meta["parent_indices"]["ligand"] if glycan.GetAtomWithIdx(i).GetAtomicNum() > 1)  # fmt: skip
                        prt = sorted(i for i in meta["parent_indices"]["protein"] if prot_mol.GetAtomWithIdx(i).GetAtomicNum() > 1)  # fmt: skip
                        ls = [index.get(atom_key(glycan, i)) for i in lig]
                        ps = [index.get(atom_key(prot_mol, i)) for i in prt]
                        if not ls or not ps or not all(ls) or not all(ps):
                            continue  # capping H or atoms added by PDBFixer
                        eid, asym = ls[0]["entity_id"], ls[0]["label_asym_id"]
                        if context_kind == "protein":
                            context, partner_atom = CONTEXT_PROTEIN, GPI.protein_atom
                        elif context_kind == "metal":
                            context, partner_atom = CONTEXT_METAL, GPI.metal_atom
                        else:
                            context = glycan_context(ls[0], ps[0], links)
                            partner_atom = GPI.partner_glycan_atom
                        if (eid, asym) not in profiles:
                            prof = URIRef(f"{root}/entity/{eid}/asym/{asym}/model/{model}/alt/{alt or 'none'}")  # fmt: skip
                            profiles[eid, asym] = prof
                            ent = entity_node(eid)
                            g.add((prof, RDF.type, GPI.InteractionProfile))
                            g.add((prof, RDFS.label, Literal(f"{pid} entity {eid} asym {asym} model {model} altloc {alt or 'none'}", lang="en")))  # fmt: skip
                            g.add((prof, DCTERMS.identifier, Literal(f"{pid}.e{eid}.{asym}.m{model}.{alt or 'none'}")))  # fmt: skip
                            g.add((prof, GPI.of_glycan_entity, ent))
                            g.add((prof, GPI.about_entry, tcarp_entry))
                            g.add((prof, GPI.label_asym_id, Literal(asym)))
                            g.add((prof, GPI.model_num, Literal(model)))
                            g.add((prof, GPI.altloc, Literal(alt or "none")))
                            g.add((prof, PROV.wasGeneratedBy, activity))
                            g.add((prof, DCTERMS.license, CCBY))
                            if (chain_fig := figs.get((eid, asym))) is not None:
                                g.add((prof, FOAF.depiction, chain_fig))
                        prof = profiles[eid, asym]
                        lid = ",".join(sorted((s["id"] for s in ls), key=int))
                        pids = ",".join(sorted((s["id"] for s in ps), key=int))
                        node = URIRef(f"{prof}/interaction/{slug}/{lid}_{pids}")
                        if (node, RDF.type, None) in g:
                            continue
                        result.interactions += 1
                        g.add((prof, GPI.has_interaction, node))
                        g.add((node, RDF.type, cls))  # what the atoms do
                        g.add((node, RDF.type, context))  # what the partners are
                        # chains and numbers from atom_site: ProLIF's residue IDs
                        # may carry segment numbers made up by prolif_safe
                        gch, gnum = (
                            ls[0]["auth"][0],
                            f"{ls[0]['auth'][1]}{ls[0]['icode']}",
                        )
                        pch, pnum = (
                            ps[0]["auth"][0],
                            f"{ps[0]['auth'][1]}{ps[0]['icode']}",
                        )
                        g.add((node, RDFS.label, Literal(f"{slug} {lres.name} {gch}{gnum} {ls[0]['atom']} - {pres.name} {pch}{pnum}", lang="en")))  # fmt: skip
                        g.add((node, DCTERMS.identifier, Literal(f"{pid}.e{eid}.{asym}.m{model}.{alt or 'none'}.{slug}.{lid}_{pids}")))  # fmt: skip
                        g.add((node, GPI.prolif_type, Literal(name)))
                        if role is not None:
                            g.add((node, GPI.glycan_role, role))
                        if context_kind == "glycan" and name in PARTNER_ROLES:
                            g.add((node, GPI.partner_role, PARTNER_ROLES[name]))
                        for s in ls:
                            g.add((node, GPI.glycan_atom, atom(s)))
                        for s in ps:
                            g.add((node, GPI.partner_atom, atom(s)))
                            g.add((node, partner_atom, atom(s)))
                        for key in MEASUREMENTS:
                            if key in meta:
                                measure(node, key, meta[key])
                        g.add((node, GPI.glycan_comp, CC[lres.name]))
                        g.add((node, GPI.glycan_auth_asym_id, Literal(gch)))
                        g.add(
                            (
                                node,
                                GPI.glycan_auth_seq_id,
                                Literal(str(ls[0]["auth"][1])),
                            )
                        )
                        if ls[0]["icode"]:
                            g.add((node, GPI.glycan_ins_code, Literal(ls[0]["icode"])))
                        g.add((node, GPI.partner_comp, CC[pres.name]))
                        g.add((node, GPI.partner_auth_asym_id, Literal(pch)))
                        g.add(
                            (
                                node,
                                GPI.partner_auth_seq_id,
                                Literal(str(ps[0]["auth"][1])),
                            )
                        )
                        if ps[0]["icode"]:
                            g.add((node, GPI.partner_ins_code, Literal(ps[0]["icode"])))
                        g.add((node, GPI.partner_label_asym_id, Literal(ps[0]["label_asym_id"])))  # fmt: skip
                        g.add((node, GPI.partner_label_seq_id, Literal(ps[0]["label_seq_id"])))  # fmt: skip
                        akey = (eid, asym, name, lres.name, gch, gnum, pres.name, pch, pnum)  # fmt: skip
                        a = agg.setdefault(akey, {"cls": cls, "role": role, "slug": slug,
                                                  "context": context,
                                                  "plabel": (ps[0]["label_asym_id"], ps[0]["label_seq_id"]),
                                                  "gseq": (ls[0]["auth"][1], ls[0]["icode"]),
                                                  "pseq": (ps[0]["auth"][1], ps[0]["icode"]),
                                                  "conf": set(), "d": [], "inst": []})  # fmt: skip
                        a["conf"].add((model, alt))
                        a["d"].append(float(meta["distance"]))
                        a["inst"].append(node)

    params["added_heavy_atoms"] = added
    params["added_atoms_minimized"] = not unminimized
    params["protein_cropped"] = any_cropped
    g.add((activity, GPI.parameters, Literal(json.dumps(params))))

    # residue-level summaries with frequencies over models / conformers
    for (eid, asym, name, gn, gch, gnum, pn, pch, pnum), a in sorted(
        agg.items(), key=str
    ):
        ent = entity_node(eid)
        present = copies.get((eid, asym), set())
        total_models = len({m for m, _ in present}) or 1
        total_conf = len(present) or 1
        models = {m for m, _ in a["conf"]}
        node = URIRef(f"{root}/entity/{eid}/asym/{asym}/residue-interaction/{a['slug']}/{gch}.{gnum}.{gn}_{pch}.{pnum}.{pn}")  # fmt: skip
        g.add((ent, GPI.has_residue_interaction, node))
        g.add((node, RDF.type, GPI.ResidueInteractionSummary))
        g.add((node, RDF.type, a["context"]))
        g.add((node, RDFS.label, Literal(f"{a['slug']} {gn} {gch}{gnum} - {pn} {pch}{pnum}: {len(models)}/{total_models} models", lang="en")))  # fmt: skip
        g.add((node, DCTERMS.identifier, Literal(f"{pid}.e{eid}.{asym}.{a['slug']}.{gch}.{gnum}.{gn}_{pch}.{pnum}.{pn}")))  # fmt: skip
        g.add((node, GPI.interaction_class, a["cls"]))
        g.add((node, GPI.prolif_type, Literal(name)))
        if a["role"] is not None:
            g.add((node, GPI.glycan_role, a["role"]))
        g.add((node, GPI.label_asym_id, Literal(asym)))
        g.add((node, GPI.glycan_comp, CC[gn]))
        g.add((node, GPI.glycan_auth_asym_id, Literal(gch)))
        g.add((node, GPI.glycan_auth_seq_id, Literal(str(a["gseq"][0]))))
        if a["gseq"][1]:
            g.add((node, GPI.glycan_ins_code, Literal(a["gseq"][1])))
        g.add((node, GPI.partner_comp, CC[pn]))
        g.add((node, GPI.partner_auth_asym_id, Literal(pch)))
        g.add((node, GPI.partner_auth_seq_id, Literal(str(a["pseq"][0]))))
        if a["pseq"][1]:
            g.add((node, GPI.partner_ins_code, Literal(a["pseq"][1])))
        g.add((node, GPI.partner_label_asym_id, Literal(a["plabel"][0])))
        g.add((node, GPI.partner_label_seq_id, Literal(a["plabel"][1])))
        g.add((node, GPI.model_count, Literal(len(models))))
        g.add((node, GPI.total_models, Literal(total_models)))
        g.add((node, GPI.model_frequency, dec(len(models) / total_models, 4)))  # fmt: skip
        g.add((node, GPI.conformer_count, Literal(len(a["conf"]))))
        g.add((node, GPI.total_conformers, Literal(total_conf)))
        g.add((node, GPI.conformer_frequency, dec(len(a["conf"]) / total_conf, 4)))  # fmt: skip
        g.add((node, GPI.min_distance, dec(min(a["d"]), 3)))  # fmt: skip
        g.add((node, GPI.mean_distance, dec(sum(a["d"]) / len(a["d"]), 3)))  # fmt: skip
        for inst in a["inst"]:
            g.add((node, GPI.has_instance, inst))
    result.summaries = len(agg)
    return result
