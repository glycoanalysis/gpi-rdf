"""Protein with hydrogens (PDBFixer, pH 7) and its exact bonds."""

from __future__ import annotations

import os
import random
from pathlib import Path

import MDAnalysis as mda
import prolif as plf
from openmm.app import PDBFile, PDBxFile
from openmm.app.internal.pdbx.reader.PdbxReader import PdbxReader
from pdbfixer import PDBFixer
from pdbfixer.pdbfixer import CCDResidueDefinition

from .cif import label_to_auth_chains, prolif_safe

CCD_ENV = "GPI_CCD_DIR"


class LocalCCDFixer(PDBFixer):
    """PDBFixer that reads Chemical Component Dictionary definitions of
    nonstandard residues from a local directory laid out as TCarpRDF does
    (``cc/{first character}/{CODE}.cif``) instead of downloading them from
    files.rcsb.org. Without a directory it behaves like PDBFixer."""

    ccd_dir: Path | None = None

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


def protein_with_h(
    src: Path, workdir: Path, ccd_dir: Path | None = None
) -> plf.Molecule:
    """Protein of an uncompressed PDB/mmCIF file with hydrogens added.

    The PDBFixer topology bonds are handed to MDAnalysis so that no bond has to
    be guessed (guessing fragments residues in large structures). Structures
    that do not fit the PDB format are written as mmCIF (read through gemmi).
    ``ccd_dir`` (default: $GPI_CCD_DIR) holds local CCD files; without it,
    definitions of nonstandard residues are downloaded from RCSB.
    """
    if ccd_dir is None and os.environ.get(CCD_ENV):
        ccd_dir = Path(os.environ[CCD_ENV])
    # OpenMM and PDBFixer place new atoms at random positions before minimising;
    # a fixed seed makes the hydrogens, and so the explicit H-bonds, reproducible
    random.seed(20261201)
    fixer = LocalCCDFixer(filename=str(src))
    fixer.ccd_dir = ccd_dir
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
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
    mol = u.select_atoms("protein").convert_to.rdkit()
    # PDBFixer keeps label_asym_id as the chain ID; rename to auth_asym_id
    return plf.Molecule(prolif_safe(mol, label_to_auth_chains(src.read_text())))
