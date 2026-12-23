"""Batch over the TCarpRDF repository (or any list of mmCIF files).

TCarpRDF layout (config ``repository.path``, /workspace/tcarprdf/repository):
  mmcif/divided/{ax}/{1ax1}.cif.gz   mmCIF synchronised from PDBj
  added.pdb, modified.pdb, obsolete.pdb   weekly lists from PDBj
  out/turtle/{code}.ttl.gz           TCarp output = entries with glycans

Every entry runs in its own process with a time limit, so that a crash or a
huge structure does not stop the batch. Failures are logged and skipped.
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from . import __version__
from .figures import install as install_vis
from .output import MANIFEST_FIELDS, read_manifest, remove_entry, write_manifest

_CODE = re.compile(r"^(?:pdb_0000)?([0-9][0-9a-z]{3})$")
DONE = {"ok", "no-interaction", "no-glycan"}
BAD = {"failed", "timeout", "invalid"}
# An entry still running after this many seconds is abandoned and converted
# again with --crop (cif.crop_polymer). Cutting the protein down to the glycan's
# neighbourhood turns an hour into twenty seconds on the structures where
# PDBFixer's annealing is the cost, but it also moves the protein's rotatable
# hydrogens a little, so a handful of hydrogen bonds differ. Measured on 20
# entries, no other kind of interaction changed and no partner was lost.
#
# Nothing predicts which entries it helps: among those 20 the wins were at
# 12k-30k atoms while 49k, 69k and 257k atom structures gained nothing, and the
# 229 entries that have timed out so far run from 198 to 2.28 M atoms. So the
# decision is not taken from the structure but from the clock: an entry that
# converts inside the limit is left exactly as it was before this existed, and
# only one that would otherwise be thrown away is cut.
CROP_AFTER = 300
# --prune removes every entry TCarp no longer has, so it judges against the
# whole of TCarp's output, not against the entries of this run. If that output
# is missing -- an unmounted volume, a TCarp run that stopped halfway -- every
# entry looks gone and the whole dataset would be removed. Ordinary weeks remove
# a handful (an entry made obsolete, or revised so that it has no glycan any
# more), so above this share of the manifest the batch stops instead.
MAX_PRUNE_RATE = 0.05


class PruneStopped(RuntimeError):
    """--prune would have removed too much; nothing was removed."""


def normalise(code: str) -> str | None:
    """4-character PDB ID in lower case, from '1AX1', '1ax1' or 'pdb_00001ax1'."""
    m = _CODE.match(code.strip().lower())
    return m.group(1) if m else None


def read_codes(path: Path) -> list[str]:
    if not path.exists():
        return []
    codes = []
    for line in path.read_text().split("\n"):
        tok = line.split()
        if tok and (c := normalise(tok[0])):
            codes.append(c)
    return list(dict.fromkeys(codes))


def tcarp_codes(repo: Path) -> set[str]:
    """Entries for which TCarp wrote Turtle (i.e. entries with glycans)."""
    d = repo / "out" / "turtle"
    if not d.is_dir():
        return set()
    return {
        c
        for f in d.iterdir()
        if f.name.endswith(".ttl.gz") and (c := normalise(f.name[: -len(".ttl.gz")]))
    }


def mmcif_path(repo: Path, code: str) -> Path | None:
    base = repo / "mmcif" / "divided" / code[1:3]
    for name in (f"{code}.cif.gz", f"{code.upper()}.cif.gz", f"{code}.cif"):
        if (base / name).exists():
            return base / name
    return None


def pid_of(code: str) -> str:
    return f"pdb_0000{code}"


def prune_codes(
    manifest: dict, have: set[str], max_rate: float = MAX_PRUNE_RATE
) -> list[str]:
    """Codes of the manifest's entries that TCarp (``have``) no longer has.

    Raises PruneStopped instead of returning more than ``max_rate`` of the
    manifest, or anything at all when TCarp has nothing: that is TCarp's output
    gone missing, not entries gone from the PDB (see MAX_PRUNE_RATE).
    """
    gone = sorted(c for p in manifest if (c := normalise(p)) and c not in have)
    if gone and (not have or len(gone) > max_rate * len(manifest)):
        raise PruneStopped(
            f"--prune would remove {len(gone)} of {len(manifest)} entries while "
            f"TCarp has {len(have)}; stopped in case TCarp's out/turtle is missing "
            f"(check it, or raise --max-prune-rate)"
        )
    return gone


# The first word of the line that names the exception. RDKit and OpenMM raise
# through Boost and print the useful part ("Element 'D' not found") on the lines
# AFTER it, ending in "RDKIT:" and "BOOST:"; taking the last line alone left
# every such failure recorded as a bare "BOOST:".
_EXCEPTION_LINE = re.compile(r"^[A-Za-z_][\w.]*(?:Error|Exception|Violation)\b")


def error_message(stderr: str, limit: int = 300) -> str:
    """The informative part of a failed entry's standard error.

    From the last line that names an exception to the end, so that the detail
    lines of a Boost or OpenMM error are kept; without such a line, the last few
    lines, which beat a single line that is often only a warning.
    """
    lines = [ln.strip() for ln in stderr.splitlines() if ln.strip()]
    if not lines:
        return ""
    start = next(
        (i for i in range(len(lines) - 1, -1, -1) if _EXCEPTION_LINE.match(lines[i])),
        None,
    )
    picked = lines[start:] if start is not None else lines[-3:]
    return " ".join(picked)[:limit]


def _attempt(cif: Path, out: Path, timeout: int, extra: list[str], env: dict) -> dict:
    """One ``gpi-rdf entry`` process, as a manifest row."""
    cmd = [sys.executable, "-m", "gpi_rdf", "entry", str(cif), "--out", str(out), "--json", *extra]  # fmt: skip
    t0 = time.monotonic()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, check=False, env=env)  # fmt: skip
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "message": f"over {timeout} s", "seconds": timeout}
    lines = [ln for ln in p.stdout.splitlines() if ln.startswith("{")]
    if p.returncode == 0 and lines:
        return json.loads(lines[-1])
    msg = error_message(p.stderr) or f"exit {p.returncode}"
    return {"status": "failed", "message": msg, "seconds": round(time.monotonic() - t0, 1)}  # fmt: skip


def _run_one(
    cif: Path,
    out: Path,
    timeout: int,
    extra: list[str],
    ccd: Path | None = None,
    crop_after: int = 0,
) -> dict:
    """One entry, converted again with --crop if it is still running after
    ``crop_after`` seconds (see CROP_AFTER). The seconds of a converted-again
    entry include the abandoned attempt, so the manifest says what it cost."""
    # one CPU thread per entry: the batch parallelises over entries, so OpenMM,
    # BLAS and RDKit must not each start a thread per core as well
    env = {**os.environ, "OPENMM_CPU_THREADS": "1", "OMP_NUM_THREADS": "1",
           "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}  # fmt: skip
    if ccd is not None:
        env["GPI_CCD_DIR"] = str(ccd)
    if not (0 < crop_after < timeout) or "--crop" in extra:
        return _attempt(cif, out, timeout, extra, env)
    row = _attempt(cif, out, crop_after, extra, env)
    if row["status"] != "timeout":
        return row
    row = _attempt(cif, out, timeout - crop_after, [*extra, "--crop"], env)
    row["seconds"] = round(float(row.get("seconds", 0)) + crop_after, 1)
    if row["status"] == "timeout":
        row["message"] = f"over {timeout} s"
    return row


def run_batch(  # noqa: PLR0912, PLR0913, PLR0915
    repo: Path | None,
    out: Path,
    *,
    mode: str = "update",
    ids: list[str] | None = None,
    files: list[Path] | None = None,
    jobs: int = 4,
    # Measured on the entries that hit the old 1800 s: without their figures
    # 3KDN takes 1472 s and 5L1B 1284 s, so 1800 left nothing in hand -- an
    # entry a little larger, or a slower day on the host, and a structure that
    # does convert is thrown away instead. Raising it is paid for only by the
    # entries that fail anyway, one process of the pool each.
    timeout: int = 3600,
    crop_after: int = CROP_AFTER,
    tcarp_filter: bool = True,
    skip_done: bool = False,
    prune: bool = False,
    max_prune_rate: float = MAX_PRUNE_RATE,
    extra: list[str] | None = None,
    log=print,
) -> dict:
    """Run the batch; returns counts per status. ``jobs`` entries run at the
    same time, each in its own process; 0 means one per CPU minus one."""
    if jobs <= 0:
        jobs = max(1, (os.cpu_count() or 2) - 1)
    out.mkdir(parents=True, exist_ok=True)
    (out / "logs").mkdir(exist_ok=True)
    manifest = read_manifest(out)
    # Entries that had already failed before this run. When one fails again it
    # is also counted as "repeated", so that the exit status can leave it out:
    # a run with --skip-done, or a small weekly update, can consist of little
    # more than such entries, and their failing again says nothing new about
    # the run (2026-12-20: 2 of 2 entries, both failing since the first full
    # run, failed the whole batch).
    known_bad = {pid for pid, row in manifest.items() if row.get("status") in BAD}
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    counts: dict[str, int] = {}

    # ---- what to process and what to remove
    obsolete: list[str] = []
    targets: list[tuple[str, Path | None]] = []
    if files:
        targets = [(f.name.split(".")[0].lower(), f) for f in files]
    else:
        assert repo is not None
        if mode == "update":
            codes = read_codes(repo / "added.pdb") + read_codes(repo / "modified.pdb")
            obsolete = read_codes(repo / "obsolete.pdb")
        elif mode == "all":
            codes = sorted(tcarp_codes(repo))
            obsolete = read_codes(repo / "obsolete.pdb")
        elif mode == "ids":
            codes = [c for i in ids or [] if (c := normalise(i))]
        else:
            raise ValueError(f"unknown mode {mode}")
        codes = list(dict.fromkeys(codes))
        if tcarp_filter and mode != "all":
            have = tcarp_codes(repo)
            codes = [c for c in codes if c in have]
        targets = [(c, mmcif_path(repo, c)) for c in codes if c not in set(obsolete)]
        # with --mode update the entries of this run are only the week's added
        # and modified ones, so what to keep comes from TCarp's whole output
        if prune and mode in ("update", "all"):
            obsolete += prune_codes(manifest, tcarp_codes(repo), max_prune_rate)

    for code in dict.fromkeys(obsolete):
        pid = pid_of(code)
        if remove_entry(out, pid) or pid in manifest:
            manifest.pop(pid, None)
            counts["removed"] = counts.get("removed", 0) + 1
            log(f"{pid}\tremoved")

    if skip_done:
        targets = [
            (c, p)
            for c, p in targets
            if not (
                (row := manifest.get(pid_of(c)))
                and row.get("status") in DONE
                and row.get("message", "").startswith(f"gpi-rdf {__version__}")
            )
        ]
    # TCarpRDF's split CCD (mmcif/cc/{X}/{CODE}.cif): no downloads from RCSB
    ccd = repo / "mmcif" / "cc" if repo and (repo / "mmcif" / "cc").is_dir() else None
    crop_after = crop_after if 0 < crop_after < timeout else 0
    log(f"{len(targets)} entries to process with {jobs} jobs (timeout {timeout} s"
        + (f", crop after {crop_after} s)" if crop_after else ")"))  # fmt: skip

    # ---- run
    install_vis(out / "figures")
    run_log = out / "logs" / f"run-{stamp}.tsv"
    with run_log.open("w", newline="") as fh:
        w = csv.DictWriter(fh, MANIFEST_FIELDS, delimiter="\t", extrasaction="ignore")
        w.writeheader()

        def record(code: str, row: dict) -> None:
            row.setdefault("pid", pid_of(code))
            row.setdefault("updated", dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat())  # fmt: skip
            if row["status"] in DONE:
                row["message"] = f"gpi-rdf {__version__}"
            w.writerow(row)
            fh.flush()
            counts[row["status"]] = counts.get(row["status"], 0) + 1
            if row["status"] in BAD and row["pid"] in known_bad:
                counts["repeated"] = counts.get("repeated", 0) + 1
            if row["status"] in DONE or row["pid"] not in manifest:
                manifest[row["pid"]] = row
            else:  # keep the last good output; note the failure
                manifest[row["pid"]] = {**manifest[row["pid"]], "status": row["status"],
                                        "message": row.get("message", ""), "updated": row["updated"]}  # fmt: skip
            log(f"{row['pid']}\t{row['status']}\t{row.get('interactions', '')}\t{row.get('seconds', '')}s\t{row.get('message', '')}")  # fmt: skip

        missing = [(c, p) for c, p in targets if p is None]
        for c, _ in missing:
            record(c, {"status": "no-mmcif", "message": "mmCIF file not found"})
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = {
                pool.submit(_run_one, p, out, timeout, extra or [], ccd, crop_after): c
                for c, p in targets
                if p is not None
            }
            for n, fut in enumerate(as_completed(futures), 1):
                record(futures[fut], fut.result())
                if n % 50 == 0:
                    write_manifest(out, manifest)
    write_manifest(out, manifest)
    log(f"done: {json.dumps(counts, sort_keys=True)}  log: {run_log}")
    return counts
