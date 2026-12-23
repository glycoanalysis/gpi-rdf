"""Small PDBx/mmCIF helpers: models and alternate conformers, atom_site index,
entities, revision date and metal ions."""

from __future__ import annotations

import math
from collections.abc import Iterator

import numpy as np
import prolif as plf
from MDAnalysis.lib.distances import capped_distance
from prolif.io.glycan import _CIF_TOKEN, SACCHARIDE_RESNAMES, _cif_loop
from rdkit import Chem
from rdkit.Geometry import Point3D

METALS = {"CA", "MG", "MN", "ZN", "FE", "CO", "NI", "CU", "CD"}
METAL_CHARGE = dict.fromkeys(METALS, 2)
_MISSING = {".", "?"}
OVERLAP = 0.5  # Å, atoms closer than this stand for the same atom
BOND_TOLERANCE = 0.45  # Å over the sum of covalent radii, as prolif.io.glycan
UNKNOWN_COMP = "UNL"  # stands in for saccharides that are part of a polymer
# Residues further than this (A) from the glycan are left out of the text handed
# to PDBFixer. Its repair of missing heavy atoms anneals the whole structure, so
# on a large model most of that time places atoms that protein_with_h then
# throws away (it keeps NEAR_CUTOFF = 12 A of the glycan). The margin over that
# cutoff keeps the cut faces, and the terminal atoms PDBFixer would add there,
# out of the part that reaches ProLIF (its longest distance is 6.5 A).
CROP_CUTOFF = 20.0
# Below this many atoms the annealing is quick and cutting only adds risk.
CROP_MIN_ATOMS = 10_000


def pdb_ids(text: str) -> tuple[str, str]:
    """(PDB ID in upper case, extended PDB ID in lower case) from the data block
    name, e.g. ("1AX1", "pdb_00001ax1")."""
    raw = text.split("\n", 1)[0].removeprefix("data_").strip()
    if raw.lower().startswith("pdb_"):
        ext = raw.lower()
        short = ext[-4:].upper() if ext.startswith("pdb_0000") else ext.upper()
    else:
        short, ext = raw.upper(), f"pdb_0000{raw.lower()}"
    return short, ext


def _tokens(line: str) -> list[str]:
    return [
        next(g for g in m.groups() if g is not None) for m in _CIF_TOKEN.finditer(line)
    ]


def _quote(token: str) -> str:
    if not token or any(ch in token for ch in " \t") or "'" in token:
        return f'"{token}"'
    if '"' in token:
        return f"'{token}'"
    return token


def _atom_site_block(text: str) -> tuple[list[str], int, int, list[str]]:
    """(lines, first row, end of rows, columns) of the _atom_site loop."""
    lines = text.splitlines()
    try:
        i = next(
            k
            for k in range(len(lines) - 1)
            if lines[k].strip() == "loop_" and lines[k + 1].startswith("_atom_site.")
        )
    except StopIteration:
        raise ValueError("no _atom_site loop") from None
    j = i + 1
    cols = []
    while lines[j].startswith("_atom_site."):
        cols.append(lines[j].split()[0][len("_atom_site.") :])
        j += 1
    k = j
    while k < len(lines) and not lines[k].startswith(("#", "loop_", "_", "data_")):
        k += 1
    return lines, j, k, cols


def conformers(
    text: str, max_models: int | None = None
) -> Iterator[tuple[int, str | None, str]]:
    """Yield (model, altloc, mmCIF text with only that model and conformer).

    For an altloc letter L, atoms without altloc and atoms with altloc L are
    kept; residues that have alternates but no L keep their first altloc, and
    atoms that have alternates but no L in a residue that has L (e.g. only O1
    of a sugar has a B position) keep their first altloc too. A residue without
    L is left out when it overlaps atoms with altloc L of another residue
    (microheterogeneity written as two residue numbers, e.g. FUL 115 altloc A
    and FUC 1115 altloc B at the same place). Microheterogeneity written as
    one residue number can share an atom without altloc that is filed under
    one of the sugars only (8QMJ: MAV 317 altloc A and BEM 317 altloc B, and
    O4, the link to the next sugar, is MAV O4 without altloc). In a conformer
    without that sugar, such an atom goes to the sugar of the conformer when
    that sugar has no atom of the name, and is left out otherwise; before, B
    kept a MAV of O4 alone. Kept atoms get label_alt_id '.' so that downstream
    readers keep them all.
    """
    lines, r0, r1, cols = _atom_site_block(text)
    c = {k: i for i, k in enumerate(cols)}
    rows = [_tokens(lines[k]) for k in range(r0, r1)]
    models = list(dict.fromkeys(r[c["pdbx_PDB_model_num"]] for r in rows))
    if max_models:
        models = models[:max_models]
    letters = sorted({r[c["label_alt_id"]] for r in rows} - _MISSING)

    def res_key(r: list[str]) -> tuple[str, str, str]:
        return (r[c["auth_asym_id"]], r[c["auth_seq_id"]], r[c["pdbx_PDB_ins_code"]])

    def atom_key(r: list[str]) -> tuple:
        return (*res_key(r), r[c["label_comp_id"]], r[c["label_atom_id"]])

    for model in models:
        mrows = [r for r in rows if r[c["pdbx_PDB_model_num"]] == model]
        res_alts: dict = {}
        atom_alts: dict = {}
        for r in mrows:
            a = r[c["label_alt_id"]]
            if a not in _MISSING:
                res_alts.setdefault(res_key(r), set()).add(a)
                atom_alts.setdefault(atom_key(r), set()).add(a)
        alt_comps = {
            (res_key(r), r[c["label_alt_id"]], r[c["label_comp_id"]]) for r in mrows
        }
        for alt in letters or [None]:
            hidden = _overlapping_residues(
                [r for r in mrows if r[c["label_alt_id"]] == alt],
                [
                    r
                    for r in mrows
                    if r[c["label_alt_id"]] not in _MISSING
                    and alt not in res_alts[res_key(r)]
                ],
                res_key,
                c,
            )
            rows_kept = []
            for r in mrows:
                a = r[c["label_alt_id"]]
                if a not in _MISSING:
                    if res_key(r) in hidden:
                        continue
                    alts = res_alts[res_key(r)]
                    target = alt if alt in alts else min(alts)
                    fallback = (
                        alt in alts
                        and (res_key(r), alt, r[c["label_comp_id"]]) in alt_comps
                        and alt not in atom_alts[atom_key(r)]
                        and a == min(atom_alts[atom_key(r)])
                    )
                    if a != target and not fallback:
                        continue
                rows_kept.append(r)
            kept = []
            for r in _shared_atoms(rows_kept, alt_comps, res_key, c):
                row = list(r)
                row[c["label_alt_id"]] = "."
                kept.append(" ".join(_quote(t) for t in row))
            yield int(model), alt, "\n".join(lines[:r0] + kept + lines[r1:]) + "\n"


def _shared_atoms(rows: list, alt_comps: set, res_key, c: dict) -> list:
    """rows, with the atoms without altloc of a sugar that has alternates but
    none in rows moved to the one sugar of the same residue number that has
    (or left out when that sugar has an atom of the name, or there is no
    single such sugar). See conformers()."""
    with_alt = {(k, comp) for k, a, comp in alt_comps if a not in _MISSING}
    present: dict = {}
    names = set()
    for r in rows:
        comp = r[c["label_comp_id"]]
        if r[c["label_alt_id"]] not in _MISSING:
            present.setdefault(res_key(r), set()).add(comp)
        names.add((res_key(r), comp, r[c["label_atom_id"]]))
    out = []
    for r in rows:
        k, comp = res_key(r), r[c["label_comp_id"]]
        here = present.get(k, set())
        if (
            r[c["label_alt_id"]] in _MISSING
            and (k, comp) in with_alt
            and comp not in here
        ):
            if len(here) != 1:
                continue
            (other,) = here
            if (k, other, r[c["label_atom_id"]]) in names:
                continue
            moved = list(r)
            for col in ("label_comp_id", "auth_comp_id"):
                if col in c:
                    moved[c[col]] = other
            out.append(moved)
            continue
        out.append(r)
    return out


def _overlapping_residues(alt_rows: list, other_rows: list, res_key, c: dict) -> set:
    """Residue keys of other_rows (alternate atoms of residues without the
    altloc of alt_rows) with an atom closer than OVERLAP to an atom of alt_rows."""
    if not alt_rows or not other_rows:
        return set()

    def xyz(rows: list) -> np.ndarray:
        return np.array([[float(r[c[f"Cartn_{x}"]]) for x in "xyz"] for r in rows])

    a, o = xyz(alt_rows), xyz(other_rows)
    lo, hi = a.min(0) - OVERLAP, a.max(0) + OVERLAP
    return {
        res_key(other_rows[i])
        for i in np.where(((o >= lo) & (o <= hi)).all(1))[0]
        if (np.linalg.norm(a - o[i], axis=1) < OVERLAP).any()
    }


def _covalent_radius(element: str) -> float:
    """RDKit covalent radius (Å), the one prolif.io.glycan bonds atoms with."""
    try:
        return Chem.GetPeriodicTable().GetRcovalent(element.capitalize())
    except RuntimeError:
        return 0.0


def _outside_largest_part(atoms: dict) -> set[int]:
    """Keys of the atoms ({key: (covalent radius, xyz)}) outside the largest
    bonded part."""

    def bonded(a: int, b: int) -> bool:
        (ra, xa), (rb, xb) = atoms[a], atoms[b]
        return math.dist(xa, xb) <= ra + rb + BOND_TOLERANCE

    parts: list[set[int]] = []
    for n in atoms:
        linked = [p for p in parts if any(bonded(n, m) for m in p)]
        parts = [p for p in parts if p not in linked] + [{n}.union(*linked)]
    keep = max(parts, key=len, default=set())
    return {n for p in parts if p is not keep for n in p}


def glycan_text(text: str, entities: dict) -> str:
    """mmCIF text for the glycan reader.

    - Saccharide residues of polymer entities (e.g. an abasic ribose in a
      nucleic acid) are not glycans: they are renamed to UNKNOWN_COMP, so that
      they are kept as non-glycan atoms (attachments are still found).
    - Atoms of a saccharide residue that are not bonded to the rest of it (by
      the rule of prolif.io.glycan; the residue lacks atoms in the deposited
      model, e.g. a ring carbon) are left out, keeping the largest connected
      part, so that the residue is one piece. Residues left with a single
      heavy atom are left out.
    """
    lines, r0, r1, cols = _atom_site_block(text)
    c = {k: i for i, k in enumerate(cols)}
    polymer = {e for e, v in entities.items() if v.get("type") == "polymer"}
    rows = [_tokens(lines[k]) for k in range(r0, r1)]
    residues: dict = {}
    for n, r in enumerate(rows):
        comp = r[c["auth_comp_id"]] if "auth_comp_id" in c else r[c["label_comp_id"]]
        if comp not in SACCHARIDE_RESNAMES:
            continue
        if r[c["label_entity_id"]] in polymer:
            for col in ("auth_comp_id", "label_comp_id"):
                if col in c:
                    r[c[col]] = UNKNOWN_COMP
            continue
        if r[c["type_symbol"]].upper() in {"H", "D"}:
            continue
        key = (
            r[c["pdbx_PDB_model_num"]],
            r[c["auth_asym_id"]],
            r[c["auth_seq_id"]],
            r[c["pdbx_PDB_ins_code"]],
            r[c["label_alt_id"]],
        )
        residues.setdefault(key, []).append(n)
    drop: set[int] = set()
    for members in residues.values():
        atoms = {
            n: (
                _covalent_radius(rows[n][c["type_symbol"]]),
                tuple(float(rows[n][c[f"Cartn_{x}"]]) for x in "xyz"),
            )
            for n in members
        }
        out = _outside_largest_part(atoms)
        if len(atoms) - len(out) < 2:  # a lone atom (e.g. only O4 deposited)
            out = set(atoms)
        drop.update(out)
    kept = [" ".join(_quote(t) for t in r) for n, r in enumerate(rows) if n not in drop]
    return "\n".join(lines[:r0] + kept + lines[r1:]) + "\n"


def polymer_text(text: str, entities: dict) -> str | None:
    """mmCIF text with only the atoms of polymer entities (None if there are
    none), for PDBFixer. Other heterogens would be removed by PDBFixer anyway,
    but OpenMM first renames some of them by their force-field aliases (e.g. the
    ligand HSD of 1UH3 to HIS), and they would then be kept as protein residues."""
    lines, r0, r1, cols = _atom_site_block(text)
    c_ent = cols.index("label_entity_id")
    polymer = {e for e, v in entities.items() if v.get("type") == "polymer"}
    kept = [lines[k] for k in range(r0, r1) if _tokens(lines[k])[c_ent] in polymer]
    if not kept:
        return None
    return "\n".join(lines[:r0] + kept + lines[r1:]) + "\n"


def crop_polymer(
    text: str, near, cutoff: float = CROP_CUTOFF, min_atoms: int = CROP_MIN_ATOMS
) -> tuple[str, bool]:
    """mmCIF text with only the residues within ``cutoff`` of ``near`` (N x 3
    coordinates, e.g. of the glycan), and whether anything was left out.

    Whole residues are kept, so no residue is handed to PDBFixer in pieces.
    Text with fewer than ``min_atoms`` atoms is returned unchanged: PDBFixer is
    quick on it and a cut chain is a risk without a gain. The text is also
    returned unchanged when nothing is near (the caller then sees the whole
    structure, as before) or when every residue is within the cutoff.
    """
    lines, r0, r1, cols = _atom_site_block(text)
    if r1 - r0 < min_atoms:
        return text, False
    c = {k: i for i, k in enumerate(cols)}
    rows = [_tokens(lines[k]) for k in range(r0, r1)]
    xyz = np.array(
        [[float(r[c[f"Cartn_{x}"]]) for x in "xyz"] for r in rows], dtype=np.float32
    )
    keys = [
        (r[c["auth_asym_id"]], r[c["auth_seq_id"]], r[c["pdbx_PDB_ins_code"]])
        for r in rows
    ]
    pairs = capped_distance(
        np.asarray(near, dtype=np.float32), xyz, cutoff, box=None,
        return_distances=False,
    )  # fmt: skip
    if not len(pairs):
        return text, False
    close = {keys[i] for i in np.unique(pairs[:, 1])}
    kept = [lines[r0 + n] for n in range(len(rows)) if keys[n] in close]
    if len(kept) == len(rows):
        return text, False
    return "\n".join(lines[:r0] + kept + lines[r1:]) + "\n", True


def atom_site_index(text: str) -> dict:
    """(auth_asym_id, auth_seq_id, ins_code, atom name) -> atom_site record."""
    cols, rows = _cif_loop(text, "_atom_site")
    c = {k: i for i, k in enumerate(cols)}
    index: dict = {}
    for r in rows:
        icode = r[c["pdbx_PDB_ins_code"]]
        name = r[c["auth_atom_id"]].strip('"')
        key = (
            r[c["auth_asym_id"]],
            int(r[c["auth_seq_id"]]),
            "" if icode in _MISSING else icode,
            name,
        )
        index.setdefault(
            key,
            {
                "id": r[c["id"]],
                "atom": name,
                "label_asym_id": r[c["label_asym_id"]],
                "label_seq_id": r[c["label_seq_id"]],
                "entity_id": r[c["label_entity_id"]],
                "comp_id": r[c["label_comp_id"]],
                "type_symbol": r[c["type_symbol"]],
                "group": r[c["group_PDB"]],
                "xyz": tuple(float(r[c[f"Cartn_{x}"]]) for x in "xyz"),
                "auth": (r[c["auth_asym_id"]], int(r[c["auth_seq_id"]])),
                "icode": "" if icode in _MISSING else icode,
            },
        )
    return index


def cif_category(text: str, category: str) -> tuple[list[str], list[list[str]]]:
    """Columns and rows of an mmCIF category, written either as a ``loop_`` or,
    when it has a single row, as ``_category.item value`` lines."""
    try:
        return _cif_loop(text, category)
    except ValueError:
        pass
    prefix = f"{category}."
    lines = text.splitlines()
    cols: list[str] = []
    row: list[str] = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(prefix):
            name, _, rest = line.partition(" ")
            cols.append(name[len(prefix) :])
            values = _tokens(rest)
            if values:
                row.append(values[0])
            elif i + 1 < len(lines) and lines[i + 1].startswith(";"):
                field = [lines[i + 1][1:]]
                i += 2
                while i < len(lines) and not lines[i].startswith(";"):
                    field.append(lines[i])
                    i += 1
                row.append("\n".join(field).strip())
            elif i + 1 < len(lines):
                i += 1
                row.append(_tokens(lines[i])[0])
        elif cols:
            break
        i += 1
    if not cols:
        raise ValueError(f"No {category} category found in the mmCIF input")
    return cols, [row]


def entity_info(text: str) -> dict:
    """entity_id -> {"type": ..., "wurcs": ...}."""
    cols, rows = cif_category(text, "_entity")
    c = {k: i for i, k in enumerate(cols)}
    info = {r[c["id"]]: {"type": r[c["type"]], "wurcs": None} for r in rows}
    try:
        cols, rows = cif_category(text, "_pdbx_entity_branch_descriptor")
    except ValueError:
        return info
    c = {k: i for i, k in enumerate(cols)}
    for r in rows:
        if r[c["type"]].upper() == "WURCS" and r[c["entity_id"]] in info:
            info[r[c["entity_id"]]]["wurcs"] = r[c["descriptor"]]
    return info


def revision_date(text: str) -> str | None:
    """Latest _pdbx_audit_revision_history.revision_date."""
    try:
        cols, rows = cif_category(text, "_pdbx_audit_revision_history")
    except ValueError:
        return None
    k = cols.index("revision_date")
    return max(r[k] for r in rows) if rows else None


def ions_molecule(index: dict) -> plf.Molecule | None:
    """Metal ions of one conformer as a ProLIF molecule (one residue each)."""
    ions = [
        (k, v)
        for k, v in index.items()
        if v["group"] == "HETATM" and v["comp_id"] in METALS
    ]
    if not ions:
        return None
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(ions))
    for n, ((chain, num, icode, name), v) in enumerate(ions):
        atom = Chem.Atom(v["type_symbol"].capitalize())
        atom.SetFormalCharge(METAL_CHARGE.get(v["comp_id"], 2))
        atom.SetNoImplicit(True)
        atom.SetMonomerInfo(
            Chem.AtomPDBResidueInfo(
                f"{name:<4}"[:4],
                residueName=v["comp_id"],
                residueNumber=num,
                chainId=chain,
                insertionCode=icode,
                isHeteroAtom=True,
            )
        )
        mol.AddAtom(atom)
        conf.SetAtomPosition(n, Point3D(*v["xyz"]))
    mol.AddConformer(conf)
    m = mol.GetMol()
    Chem.SanitizeMol(m)
    return plf.Molecule.from_rdkit(prolif_safe(m))


RESNUM_PROP = "gpi_resnum"


def label_to_auth_chains(text: str) -> dict[str, str]:
    """label_asym_id -> auth_asym_id of the atom_site records, when OpenMM
    (PDBFixer) names chains by label_asym_id; empty when it names them by
    auth_asym_id already.

    OpenMM takes the column with more distinct values (label_asym_id when
    heterogens have chains of their own, auth_asym_id when there are as many),
    whereas the atom_site index and the glycan are keyed by auth_asym_id."""
    cols, rows = _cif_loop(text, "_atom_site")
    c = {k: i for i, k in enumerate(cols)}
    labels = {r[c["label_asym_id"]]: r[c["auth_asym_id"]] for r in rows}
    if len(labels) > len(set(labels.values())):
        return labels
    return {}


def prolif_safe(mol: Chem.Mol, chains: dict[str, str] | None = None) -> Chem.Mol:
    """Make the residue info of ``mol`` usable by ProLIF, in place.

    * chain IDs are renamed through ``chains`` (label -> auth);
    * ProLIF identifies a residue by name, number, segment and chain, not by
      insertion code, so residues with an insertion code (e.g. Kabat 82, 82A,
      82B of an antibody) get a segment number of their own;
    * ProLIF stores residue numbers as uint32, so negative numbers are made
      positive, also with a segment number of their own;
    * stereochemistry is removed (it plays no part in the interactions):
      RDKit's SplitMolByPDBResidues, which ProLIF splits residues with, keeps
      the stereo atoms of double bonds as indices of the whole molecule, and
      copying such a residue reads past its atoms (segmentation fault, e.g.
      the NMR model 8 of 1DQB, where the MDAnalysis converter infers a double
      bond with E stereo).

    The atom_site residue number is kept in the ``gpi_resnum`` atom property
    and the insertion code in the residue info, so :func:`atom_key` still
    finds the atom_site record."""
    Chem.RemoveStereochemistry(mol)
    segments: dict[tuple[int, str, bool], int] = {}
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is None:
            continue
        changed = False
        if chains and (auth := chains.get(info.GetChainId().strip())) is not None:
            if auth != info.GetChainId().strip():
                info.SetChainId(auth)
                changed = True
        num, icode = info.GetResidueNumber(), info.GetInsertionCode().strip()
        if num < 0 or icode:
            atom.SetIntProp(RESNUM_PROP, num)
            key = (info.GetSegmentNumber(), icode, num < 0)
            seg = segments.setdefault(key, 1000 + len(segments))
            info.SetResidueNumber(abs(num))
            info.SetSegmentNumber(seg)
            changed = True
        if changed:
            atom.SetMonomerInfo(info)
    return mol


def atom_key(mol: Chem.Mol, idx: int) -> tuple[str, int, str, str]:
    """Key of an RDKit atom in the atom_site index."""
    atom = mol.GetAtomWithIdx(idx)
    info = atom.GetPDBResidueInfo()
    num = (
        atom.GetIntProp(RESNUM_PROP)
        if atom.HasProp(RESNUM_PROP)
        else info.GetResidueNumber()
    )
    return (
        info.GetChainId().strip(),
        num,
        info.GetInsertionCode().strip(),
        info.GetName().strip(),
    )
