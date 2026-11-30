"""Small PDBx/mmCIF helpers: models and alternate conformers, atom_site index,
entities, revision date and metal ions."""

from __future__ import annotations

from collections.abc import Iterator

import prolif as plf
from prolif.io.glycan import _CIF_TOKEN, _cif_loop
from rdkit import Chem
from rdkit.Geometry import Point3D

METALS = {"CA", "MG", "MN", "ZN", "FE", "CO", "NI", "CU", "CD"}
METAL_CHARGE = dict.fromkeys(METALS, 2)
_MISSING = {".", "?"}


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
    kept; residues that have alternates but no L keep their first altloc. Kept
    atoms get label_alt_id '.' so that downstream readers keep them all.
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

    for model in models:
        mrows = [r for r in rows if r[c["pdbx_PDB_model_num"]] == model]
        res_alts: dict = {}
        for r in mrows:
            if r[c["label_alt_id"]] not in _MISSING:
                res_alts.setdefault(res_key(r), set()).add(r[c["label_alt_id"]])
        for alt in letters or [None]:
            kept = []
            for r in mrows:
                a = r[c["label_alt_id"]]
                if a not in _MISSING:
                    alts = res_alts[res_key(r)]
                    if a != (alt if alt in alts else min(alts)):
                        continue
                row = list(r)
                row[c["label_alt_id"]] = "."
                kept.append(" ".join(_quote(t) for t in row))
            yield int(model), alt, "\n".join(lines[:r0] + kept + lines[r1:]) + "\n"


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
            },
        )
    return index


def entity_info(text: str) -> dict:
    """entity_id -> {"type": ..., "wurcs": ...}."""
    cols, rows = _cif_loop(text, "_entity")
    c = {k: i for i, k in enumerate(cols)}
    info = {r[c["id"]]: {"type": r[c["type"]], "wurcs": None} for r in rows}
    try:
        cols, rows = _cif_loop(text, "_pdbx_entity_branch_descriptor")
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
        cols, rows = _cif_loop(text, "_pdbx_audit_revision_history")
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
    return plf.Molecule.from_rdkit(m)


def atom_key(mol: Chem.Mol, idx: int) -> tuple[str, int, str, str]:
    """Key of an RDKit atom in the atom_site index."""
    info = mol.GetAtomWithIdx(idx).GetPDBResidueInfo()
    return (
        info.GetChainId().strip(),
        info.GetResidueNumber(),
        info.GetInsertionCode().strip(),
        info.GetName().strip(),
    )
