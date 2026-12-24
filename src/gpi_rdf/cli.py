"""gpi-rdf command line.

gpi-rdf entry FILE.cif[.gz] --out OUT        one entry
gpi-rdf batch --repository REPO --out OUT    TCarpRDF repository (update/all/ids)
gpi-rdf batch --files a.cif.gz ... --out OUT any mmCIF files
gpi-rdf pack --out OUT                       gpi.tar.gz + dataset.ttl + gpi.ttl
gpi-rdf stats --out OUT                      counts and sizes
gpi-rdf validate FILE.ttl[.gz] ...           SHACL check
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from pathlib import Path

from . import __version__
from .batch import CROP_AFTER, MAX_PRUNE_RATE, PruneStopped, run_batch


def _entry_opts(p: argparse.ArgumentParser) -> None:
    p.add_argument("--figure-base", default=None, help="URL prefix of the figures")
    p.add_argument("--max-models", type=int, help="first N models only")
    p.add_argument("--no-check", action="store_true", help="skip SHACL validation")
    p.add_argument("--no-figures", action="store_true")
    p.add_argument("--crop", action="store_true",
                   help="hand PDBFixer only the glycan's neighbourhood, not the "
                        "whole protein (faster, different hydrogens; see "
                        "cif.crop_polymer)")  # fmt: skip
    p.add_argument("--no-glycan-glycan", action="store_true",
                   help="skip the interactions of the glycan with itself")  # fmt: skip
    p.add_argument("--glycan-contacts", action="store_true",
                   help="also van der Waals and hydrophobic between saccharides")  # fmt: skip


def _entry_extra(a: argparse.Namespace) -> list[str]:
    extra = []
    if a.figure_base:
        extra += ["--figure-base", a.figure_base]
    if a.max_models:
        extra += ["--max-models", str(a.max_models)]
    if a.no_check:
        extra.append("--no-check")
    if a.no_figures:
        extra.append("--no-figures")
    if a.crop:
        extra.append("--crop")
    if a.no_glycan_glycan:
        extra.append("--no-glycan-glycan")
    if a.glycan_contacts:
        extra.append("--glycan-contacts")
    return extra


def batch_status(counts: dict, max_failure_rate: float) -> int:
    """Exit status of a batch: 1 when more than ``max_failure_rate`` of its
    entries failed. Entries that had already failed before the run and failed
    again ("repeated") are left out of both sides of the fraction, so a run
    that only retried known failures passes."""
    from .batch import BAD

    repeated = counts.get("repeated", 0)
    bad = sum(counts.get(s, 0) for s in BAD) - repeated
    total = (
        sum(v for k, v in counts.items() if k not in ("removed", "repeated")) - repeated
    )
    return 1 if total and bad / total > max_failure_rate else 0


def main(argv: list[str] | None = None) -> int:  # noqa: PLR0911
    ap = argparse.ArgumentParser(prog="gpi-rdf", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)  # fmt: skip
    ap.add_argument("--version", action="version", version=f"gpi-rdf {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    e = sub.add_parser("entry", help="convert one mmCIF file")
    e.add_argument("cif", type=Path)
    e.add_argument("--out", type=Path, required=True)
    e.add_argument("--json", action="store_true", help="print the result as JSON")
    _entry_opts(e)

    b = sub.add_parser("batch", help="convert many entries")
    src = b.add_mutually_exclusive_group(required=True)
    src.add_argument("--repository", type=Path, help="TCarpRDF repository directory")
    src.add_argument("--files", type=Path, nargs="+", help="mmCIF files")
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--mode", choices=["update", "all", "ids"], default="update",
                   help="update: added+modified (and remove obsolete); all: every "
                        "TCarp entry; ids: --ids only")  # fmt: skip
    b.add_argument("--ids", nargs="*", help="PDB IDs for --mode ids")
    b.add_argument(
        "--jobs",
        type=int,
        default=4,
        help="entries processed at the same time (0: CPUs - 1)",
    )
    b.add_argument("--timeout", type=int, default=3600, help="seconds per entry")
    b.add_argument("--crop-after", type=int, default=CROP_AFTER,
                   help="seconds after which an entry is abandoned and converted "
                        "again with --crop (0: never)")  # fmt: skip
    b.add_argument("--no-tcarp-filter", action="store_true",
                   help="do not restrict to entries with TCarp output")  # fmt: skip
    b.add_argument("--skip-done", action="store_true",
                   help="skip entries already done with this version (resume)")  # fmt: skip
    b.add_argument("--prune", action="store_true",
                   help="with --mode update or all: remove entries TCarp no "
                        "longer has")  # fmt: skip
    b.add_argument("--max-prune-rate", type=float, default=MAX_PRUNE_RATE,
                   help="stop instead of pruning more than this fraction of the "
                        "entries (TCarp's output is then likely missing)")  # fmt: skip
    b.add_argument("--max-failure-rate", type=float, default=0.2,
                   help="exit 1 when more entries than this fraction fail; entries "
                        "that had already failed before and fail again are left out")  # fmt: skip
    _entry_opts(b)

    k = sub.add_parser("pack", help="write gpi.tar.gz, dataset.ttl and gpi.ttl")
    k.add_argument("--out", type=Path, required=True)
    k.add_argument("--public-base", default=None)
    k.add_argument("--jobs", type=int, default=4,
                   help="processes reading the Turtle for the CH-pi geometry bins and "
                        "the hydrogen-bond atom counts (0: CPUs - 1); entries already "
                        "read are cached in OUT/geometry and OUT/hbond-atoms")  # fmt: skip

    s = sub.add_parser("stats", help="counts and sizes of the output")
    s.add_argument("--out", type=Path, required=True)

    v = sub.add_parser("validate", help="SHACL check of Turtle files")
    v.add_argument("ttl", type=Path, nargs="+")

    a = ap.parse_args(argv)

    if a.cmd == "entry":
        from .convert import DEFAULT_FIGURE_BASE
        from .entry import run_entry

        row = run_entry(a.cif, a.out, figure_base=a.figure_base or DEFAULT_FIGURE_BASE,
                        max_models=a.max_models, check=not a.no_check,
                        figures=not a.no_figures,
                        glycan_glycan=not a.no_glycan_glycan,
                        glycan_contacts=a.glycan_contacts,
                        crop=a.crop)  # fmt: skip
        print(
            json.dumps(row) if a.json else "\t".join(f"{k}={v}" for k, v in row.items())
        )
        return 0

    if a.cmd == "batch":
        try:
            counts = run_batch(a.repository, a.out, mode=a.mode, ids=a.ids,
                               files=a.files, jobs=a.jobs, timeout=a.timeout,
                               crop_after=a.crop_after,
                               tcarp_filter=not a.no_tcarp_filter,
                               skip_done=a.skip_done, prune=a.prune,
                               max_prune_rate=a.max_prune_rate,
                               extra=_entry_extra(a))  # fmt: skip
        except PruneStopped as err:
            print(f"gpi-rdf: {err}", file=sys.stderr)
            return 2
        return batch_status(counts, a.max_failure_rate)

    if a.cmd == "pack":
        from .pack import DEFAULT_PUBLIC_BASE, pack, stats

        jobs = a.jobs if a.jobs > 0 else max(1, (os.cpu_count() or 2) - 1)
        tar = pack(a.out, a.public_base or DEFAULT_PUBLIC_BASE, jobs=jobs)

        def errors(d: str) -> int:
            err = a.out / d / "errors.tsv"
            return len(err.read_text().splitlines()) if err.exists() else 0

        print(json.dumps({**stats(a.out), "tar": str(tar), "tar_bytes": tar.stat().st_size,
                          "chpi_geometry_errors": errors("geometry"),
                          "hbond_atoms_errors": errors("hbond-atoms")}))  # fmt: skip
        return 0

    if a.cmd == "stats":
        from .pack import stats

        print(json.dumps(stats(a.out), indent=1))
        return 0

    if a.cmd == "validate":
        from rdflib import Graph

        from .validate import validate

        bad = 0
        for f in a.ttl:
            g = Graph()
            data = gzip.open(f).read() if f.suffix == ".gz" else f.read_bytes()
            g.parse(data=data, format="turtle")
            ok, report = validate(g)
            print(f"{f}\t{'conforms' if ok else 'VIOLATION'}")
            if not ok:
                bad += 1
                print(report, file=sys.stderr)
        return 1 if bad else 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
