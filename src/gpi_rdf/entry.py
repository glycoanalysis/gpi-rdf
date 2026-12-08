"""Process one entry and place its output (used by the batch in a subprocess)."""

from __future__ import annotations

import datetime as dt
import os
import shutil
import tempfile
import time
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from .convert import DEFAULT_FIGURE_BASE, convert_entry
from .output import remove_entry, replace_dir, write_gz_atomic
from .validate import validate


def prolif_version() -> str:
    """ProLIF version; the Docker image sets GPI_PROLIF_VERSION to the commit
    (an archive install has no version of its own)."""
    if os.environ.get("GPI_PROLIF_VERSION"):
        return os.environ["GPI_PROLIF_VERSION"]
    try:
        return version("prolif")
    except PackageNotFoundError:
        return "unknown"


def run_entry(
    cif: Path,
    out: Path,
    *,
    figure_base: str = DEFAULT_FIGURE_BASE,
    max_models: int | None = None,
    check: bool = True,
    figures: bool = True,
    glycan_glycan: bool = True,
    glycan_contacts: bool = False,
    crop: bool = False,
) -> dict:
    """Convert one mmCIF file and place the result under ``out``.

    status: ok | no-interaction (nothing published, old output removed) |
    invalid (graph kept in OUT/invalid, old published output kept)
    """
    t0 = time.monotonic()
    out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=".work-", dir=out))
    try:
        res = convert_entry(
            cif,
            work,
            figure_base=figure_base,
            max_models=max_models,
            prolif_version=prolif_version(),
            figures=figures,
            glycan_glycan=glycan_glycan,
            glycan_contacts=glycan_contacts,
            crop=crop,
        )
        row = {
            "pid": res.pid,
            "interactions": res.interactions,
            "summaries": res.summaries,
            "conformers": res.conformers,
            "triples": len(res.graph),
            "figures": len(res.figures),
            "revision_date": res.revision_date or "",
            "bytes": 0,
            "message": "",
        }
        if res.empty:
            remove_entry(out, res.pid)
            row["status"] = "no-interaction" if res.conformers else "no-glycan"
        else:
            ok, report = validate(res.graph) if check else (True, "")
            if ok:
                row["bytes"] = write_gz_atomic(res.graph, out / "turtle" / f"{res.pid}.ttl.gz")  # fmt: skip
                if res.figures:
                    replace_dir(res.figdir, out / "figures" / res.pid)
                elif (out / "figures" / res.pid).exists():
                    shutil.rmtree(out / "figures" / res.pid)
                for f in (out / "invalid").glob(f"{res.pid}.*"):
                    f.unlink()
                row["status"] = "ok"
            else:
                write_gz_atomic(res.graph, out / "invalid" / f"{res.pid}.ttl.gz")
                (out / "invalid" / f"{res.pid}.shacl.txt").write_text(report)
                row["status"] = "invalid"
                row["message"] = "SHACL violation, see invalid/"
    finally:
        shutil.rmtree(work, ignore_errors=True)
    row["seconds"] = round(time.monotonic() - t0, 1)
    row["updated"] = dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()
    return row
