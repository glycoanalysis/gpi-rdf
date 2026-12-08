"""RDF namespaces used by GPI."""

from rdflib import Graph, Namespace, URIRef

GPI = Namespace("http://glyconavi.org/ontology/gpi#")
SIO = Namespace("http://semanticscience.org/resource/")
OBO = Namespace("http://purl.obolibrary.org/obo/")
PROV = Namespace("http://www.w3.org/ns/prov#")
PAV = Namespace("http://purl.org/pav/")
FOAF = Namespace("http://xmlns.com/foaf/0.1/")
DCTERMS = Namespace("http://purl.org/dc/terms/")
GLYCAN = Namespace("http://purl.jp/bio/12/glyco/glycan#")
CC = Namespace("https://rdf.wwpdb.org/cc/")
VOID = Namespace("http://rdfs.org/ns/void#")
DCAT = Namespace("http://www.w3.org/ns/dcat#")
SKOS = Namespace("http://www.w3.org/2004/02/skos/core#")
# TCarpRDF's vocabulary, for the class of the TCarp entry GPI links to
TCARP = Namespace("http://glyconavi.org/ontology/pdb#")

CCBY = URIRef("http://creativecommons.org/licenses/by/4.0/")
CC0 = URIRef("http://creativecommons.org/publicdomain/zero/1.0/")
GRAPH = URIRef("http://glyconavi.org/gpi")
DATASET = URIRef("http://glycoinfo.org/gpi/dataset")

_PREFIXES = {
    "gpi": GPI,
    "sio": SIO,
    "obo": OBO,
    "prov": PROV,
    "pav": PAV,
    "foaf": FOAF,
    "dcterms": DCTERMS,
    "glycan": GLYCAN,
    "ccrdf": CC,
    "skos": SKOS,
    "void": VOID,
    "tcarp": TCARP,
}


def bind(g: Graph) -> None:
    for prefix, ns in _PREFIXES.items():
        g.bind(prefix, ns)
