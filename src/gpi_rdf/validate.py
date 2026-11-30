"""SHACL validation of GPI graphs."""

from __future__ import annotations

from functools import cache
from importlib.resources import files

from rdflib import Graph


@cache
def _shapes() -> Graph:
    return Graph().parse(
        data=files("gpi_rdf.data").joinpath("gpi-shapes.ttl").read_text(),
        format="turtle",
    )


@cache
def _ontology() -> Graph:
    return Graph().parse(
        data=files("gpi_rdf.data").joinpath("gpi.ttl").read_text(), format="turtle"
    )


def validate(g: Graph) -> tuple[bool, str]:
    """(conforms, report text). Subclasses come from the GPI vocabulary (RDFS
    inference), e.g. gpi:CHPiInteraction is a gpi:NoncovalentInteraction."""
    from pyshacl import validate as shacl

    conforms, _, text = shacl(
        g,
        shacl_graph=_shapes(),
        ont_graph=_ontology(),
        inference="rdfs",
        advanced=True,
    )
    return bool(conforms), str(text)
