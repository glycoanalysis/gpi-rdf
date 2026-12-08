"""Protein with hydrogens (PDBFixer, pH 7) and its exact bonds."""

from __future__ import annotations

import os
import random
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import prolif as plf
from MDAnalysis.lib.distances import capped_distance
from openmm.app import PDBFile, PDBxFile
from openmm.app.internal.pdbx.reader.PdbxReader import PdbxReader
from pdbfixer import PDBFixer
from pdbfixer.pdbfixer import CCDResidueDefinition

from .cif import label_to_auth_chains, prolif_safe

CCD_ENV = "GPI_CCD_DIR"
# Both random number generators that decide where the added atoms end up: the
# Python one PDBFixer uses to place them before minimising, and the OpenMM one
# driving the Langevin dynamics that anneals them. Left to itself OpenMM takes a
# random seed, so the same entry could gain or lose an interaction between two
# runs of the same version.
SEED = 20261201
# PDBFixer minimises added heavy atoms against every atom of the structure; with
# thousands of them (cryo-EM models without side chains) that takes hours. Above
# this many, the atoms keep the template positions overlaid on the residue.
MAX_MINIMIZED_ATOMS = 500
# Only protein residues with an atom this close (in Angstrom) to the glycan are
# handed to ProLIF. The longest ProLIF distance used is 6.5 A (pi stacking), so
# the cut ends of the selection (more than 10 A away) cannot take part; on large
# cryo-EM structures the RDKit conversion of the whole protein takes an hour.
NEAR_CUTOFF = 12.0


class LocalCCDFixer(PDBFixer):
    """PDBFixer that reads Chemical Component Dictionary definitions of
    nonstandard residues from a local directory laid out as TCarpRDF does
    (``cc/{first character}/{CODE}.cif``) instead of downloading them from
    files.rcsb.org. Without a directory it behaves like PDBFixer."""

    ccd_dir: Path | None = None
    added_heavy_atoms: int = 0
    minimized: bool = True

    def _downloadCCDDefinition(self, residueName):  # noqa: N802 (PDBFixer API)
        if self.ccd_dir is None:
            return super()._downloadCCDDefinition(residueName)
        name = residueName.upper()
        if name not in self._ccdCache:
            path = self.ccd_dir / name[:1] / f"{name}.cif"
            definition = None
            if path.exists():
                with path.open() as fh:
                    definition = CCDResidueDefinition.fromReader(PdbxReader(fh))
            self._ccdCache[name] = definition
        return self._ccdCache[name]

    def addMissingAtoms(self, seed=None):  # noqa: N802 (PDBFixer API)
        """PDBFixer's, without the annealing when there is too much to place."""
        self.added_heavy_atoms = sum(len(v) for v in self.missingAtoms.values()) + sum(
            len(v) for v in self.missingTerminals.values()
        )
        self.minimized = self.added_heavy_atoms <= MAX_MINIMIZED_ATOMS
        if self.minimized:
            return super().addMissingAtoms(seed)
        # the last step of PDBFixer.addMissingAtoms, without the minimisation
        topology, positions, _, _ = self._addAtomsToTopology(False, False)
        self.topology, self.positions = topology, positions
        return None


# Hydrogen isotopes as the hydrogen they are. A neutron structure deposits its
# hydrogens as deuterium; MDAnalysis' PDB parser does not know the element and
# leaves it blank, and RDKit rejects both the blank and "D" ("Element not
# found"), which failed the whole entry.
ISOTOPES_OF_H = {"D": "H", "T": "H"}


def topology_elements(topology) -> list[str]:
    """Element symbols of an OpenMM topology, for MDAnalysis.

    PDBFixer knows the element of every atom it writes, so take them from there
    instead of letting the PDB parser guess them back out of the file.
    """
    return [
        ISOTOPES_OF_H.get(a.element.symbol, a.element.symbol) if a.element else ""
        for a in topology.atoms()
    ]


def protein_with_h(
    src: Path, workdir: Path, ccd_dir: Path | None = None, near=None, cropped=False
) -> tuple[plf.Molecule | None, dict]:
    """Protein of an uncompressed PDB/mmCIF file with hydrogens added.

    The PDBFixer topology bonds are handed to MDAnalysis so that no bond has to
    be guessed (guessing fragments residues in large structures). Structures
    that do not fit the PDB format are written as mmCIF (read through gemmi).
    ``ccd_dir`` (default: $GPI_CCD_DIR) holds local CCD files; without it,
    definitions of nonstandard residues are downloaded from RCSB.
    ``near`` (N x 3 coordinates, e.g. of the glycan) keeps only the residues
    within NEAR_CUTOFF of them (the molecule is None when no residue is that
    close). Also returns what PDBFixer did: ``added_heavy_atoms`` and whether
    they were ``minimized``.

    ``cropped`` says that ``src`` is already cut down to the neighbourhood of
    the glycan (cif.crop_polymer). The chains then end where the cut was made,
    not where the molecule does, so the terminal atoms PDBFixer would add there
    stand for nothing; they are left out. They would also count towards
    MAX_MINIMIZED_ATOMS and could switch off the minimisation of the atoms that
    do matter.
    """
    if ccd_dir is None and os.environ.get(CCD_ENV):
        ccd_dir = Path(os.environ[CCD_ENV])
    # OpenMM and PDBFixer place new atoms at random positions before minimising;
    # a fixed seed makes the hydrogens, and so the explicit H-bonds, reproducible
    random.seed(SEED)
    fixer = LocalCCDFixer(filename=str(src))
    fixer.ccd_dir = ccd_dir
    fixer.removeHeterogens(keepWater=False)
    if fixer.topology.getNumAtoms() == 0:  # no polymer at all (glycan-only entry)
        return None, {"added_heavy_atoms": 0, "minimized": True, "cropped": cropped}
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    if cropped:
        fixer.missingTerminals = {}
    fixer.addMissingAtoms(seed=SEED)
    fixer.addMissingHydrogens(7.0)
    fits_pdb = fixer.topology.getNumAtoms() <= 99_999 and all(
        len(chain.id) <= 1 for chain in fixer.topology.chains()
    )
    out = workdir / ("receptor_h.pdb" if fits_pdb else "receptor_h.cif")
    with out.open("w") as fh:
        writer = PDBFile if fits_pdb else PDBxFile
        writer.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)
    bonds = [(b.atom1.index, b.atom2.index) for b in fixer.topology.bonds()]
    u = mda.Universe(str(out))
    u.add_TopologyAttr("bonds", bonds)
    u.add_TopologyAttr("elements", topology_elements(fixer.topology))
    sel = u.select_atoms("protein")
    if near is not None:
        pairs = capped_distance(
            np.asarray(near, dtype=np.float32), sel.positions, NEAR_CUTOFF, box=None,
            return_distances=False,
        )  # fmt: skip
        sel = (
            sel[np.unique(pairs[:, 1])].residues.atoms & sel if len(pairs) else sel[[]]
        )
    info = {
        "added_heavy_atoms": fixer.added_heavy_atoms,
        "minimized": fixer.minimized,
        "cropped": cropped,
    }
    if sel.n_atoms == 0:
        return None, info
    mol = sel.convert_to.rdkit()
    # PDBFixer keeps label_asym_id as the chain ID; rename to auth_asym_id
    return plf.Molecule(prolif_safe(mol, label_to_auth_chains(src.read_text()))), info
