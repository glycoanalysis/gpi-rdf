"""The vis-network files the 2D diagrams need, served next to them.

ProLIF's diagram template loads vis-network from unpkg.com, so every published
figure made the reader fetch a third-party CDN to render at all -- a dependency
on someone else's uptime, and the reader's address handed to that CDN. The two
files are 680 KB together, so one copy beside the figures costs far less than
the figures themselves and nothing is fetched from outside.

They are dual licensed Apache-2.0 / MIT, and the notice is inside each file.
"""

from __future__ import annotations

import shutil
from pathlib import Path

# The URLs in prolif/plotting/network/network.html, and the file each becomes.
CDN_FILES = {
    "https://unpkg.com/vis-network@9.0.4/dist/vis-network.min.js": "vis-network.min.js",
    "https://unpkg.com/vis-network@9.0.4/dist/dist/vis-network.min.css": "vis-network.min.css",  # fmt: skip
}
# Directory beside the per-entry figure directories (figures/{pid}/*.html), so
# that a figure reaches it as ../vis/...
VIS_DIR = "vis"
SOURCE = Path(__file__).parent / "data" / VIS_DIR


def localise(html: str, prefix: str = f"../{VIS_DIR}") -> str:
    """The diagram with its CDN URLs pointing at the copy beside it."""
    for url, name in CDN_FILES.items():
        html = html.replace(url, f"{prefix}/{name}")
    return html


def localise_file(path: Path) -> None:
    """Rewrite a saved diagram in place."""
    path.write_text(localise(path.read_text()))


def install(figures: Path) -> None:
    """Put the vis-network files in ``figures/vis`` (nothing if already there).

    Called where the whole output is written, not per entry: the entries run in
    parallel processes, and each one replaces only its own ``figures/{pid}``.
    """
    target = figures / VIS_DIR
    target.mkdir(parents=True, exist_ok=True)
    for name in CDN_FILES.values():
        src = SOURCE / name
        dst = target / name
        if src.is_file() and (not dst.is_file() or dst.stat().st_size != src.stat().st_size):  # fmt: skip
            shutil.copyfile(src, dst)
