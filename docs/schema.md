# GPI schema

What the RDF looks like, so that a query can be written without reading the
Turtle. Vocabulary: `http://glyconavi.org/ontology/gpi#` (`gpi:`), shipped in
`src/gpi_rdf/data/gpi.ttl` and in every `gpi.tar.gz`.

## The nodes

```mermaid
graph TD
    TCARP["glyconavi:TCarpEntry<br/><i>http://glycoinfo.org/pdb/pdb_00001ax1</i>"]
    ENTRY["gpi:InteractionEntry<br/>the glycan interactions of one PDB entry<br/><i>…/pdb_00001ax1/gpi</i>"]
    PDB["identifiers.org<br/><i>http://identifiers.org/pdb/1AX1</i>"]
    WWENT["wwPDB entity (TCarp's form)<br/><i>https://rdf.wwpdb.org/pdb/pdb_00001ax1/entity/2</i>"]
    ENTITY["gpi:GlycanEntity<br/>one saccharide entity of the entry<br/><i>…/gpi/entity/2</i>"]
    PROFILE["gpi:InteractionProfile<br/>one copy, one model, one altloc<br/><i>…/entity/2/asym/B/model/1/alt/none</i>"]
    INT["gpi:NoncovalentInteraction<br/>+ one gpi:InteractionContext<br/><i>…/interaction/hbond-donor/1879_1893</i>"]
    SUM["gpi:ResidueInteractionSummary<br/>+ one gpi:InteractionContext<br/>one residue pair over all models"]
    MEAS["measurement<br/>gpi:InteratomicDistance, angles…"]
    FIG["gpi:InteractionFigure<br/>one per glycan chain"]
    ATOM["wwPDB atom_site<br/><i>https://rdf.wwpdb.org/pdb/…/atom_site/1879</i>"]
    CC["wwPDB chemical component<br/><i>https://rdf.wwpdb.org/cc/NAG</i>"]
    ACT["prov:Activity<br/>software, version, parameters"]

    ENTRY -->|gpi:about_entry| TCARP
    ENTRY -->|gpi:has_glycan_entity| ENTITY
    ENTITY -->|dcterms:isPartOf| ENTRY
    ENTRY -->|rdfs:seeAlso| PDB
    TCARP -->|rdfs:seeAlso| PDB
    ENTITY -->|gpi:about_entry| TCARP
    ENTITY -->|gpi:has_entity| WWENT
    PROFILE -->|gpi:of_glycan_entity| ENTITY
    PROFILE -->|gpi:has_interaction| INT
    PROFILE -->|foaf:depiction| FIG
    PROFILE -->|prov:wasGeneratedBy| ACT
    ENTITY -->|gpi:has_residue_interaction| SUM
    SUM -->|gpi:has_instance| INT
    SUM -->|gpi:interaction_class| CLS["the type class"]
    INT -->|sio:has measurement value| MEAS
    INT -->|gpi:glycan_atom| ATOM
    INT -->|gpi:partner_atom| ATOM
    INT -->|gpi:glycan_comp / gpi:partner_comp| CC
```

## Two classes on every interaction

An interaction has a **type** (how the atoms interact) and a **context** (what
the two partners are). They are independent, so each interaction and each
summary carries one class from each hierarchy rather than one class out of
their product.

```mermaid
graph LR
    subgraph "axis 1 — type"
        I[gpi:Interaction] --> NC[gpi:NoncovalentInteraction]
        NC --> HB[gpi:HydrogenBond]
        NC --> CH[gpi:CHPiInteraction]
        NC --> SB[gpi:SaltBridge]
        NC --> HC[gpi:HydrophobicContact]
        NC --> PS[gpi:PiStacking]
        PS --> FF[gpi:FaceToFacePiStacking]
        PS --> EF[gpi:EdgeToFacePiStacking]
        NC --> CP[gpi:CationPiInteraction]
        NC --> XB[gpi:HalogenBond]
        NC --> VDW[gpi:VanDerWaalsContact]
        NC --> MC[gpi:MetalCoordination]
    end
```

```mermaid
graph LR
    subgraph "axis 2 — context"
        CTX[gpi:InteractionContext] --> GP[gpi:GlycanProteinInteraction]
        CTX --> GM[gpi:GlycanMetalInteraction]
        CTX --> GG[gpi:GlycanGlycanInteraction]
        GG --> IR[gpi:IntraResidueInteraction]
        GG --> IC[gpi:IntraChainInteraction]
        IC --> AR[gpi:AdjacentResidueInteraction]
        GG --> XC[gpi:InterChainInteraction]
    end
```

An instance therefore reads:

```turtle
<…/entity/2/asym/B/model/1/alt/none/interaction/hbond-implicit-donor/1879_1893>
    a gpi:HydrogenBond , gpi:AdjacentResidueInteraction ;
    dcterms:identifier "pdb_00001ax1.e2.B.m1.none.hbond-implicit-donor.1879_1893" ;
    rdfs:label "hbond-implicit-donor NAG B2 O3 - BMA B3 O5"@en ;
    gpi:prolif_type "ImplicitHBDonor" ;
    gpi:glycan_atom          <https://rdf.wwpdb.org/pdb/pdb_00001ax1/atom_site/1879> ;
    gpi:partner_atom         <https://rdf.wwpdb.org/pdb/pdb_00001ax1/atom_site/1893> ;
    gpi:partner_glycan_atom  <https://rdf.wwpdb.org/pdb/pdb_00001ax1/atom_site/1893> ;
    gpi:glycan_role  gpi:Donor ;
    gpi:partner_role gpi:Acceptor ;
    gpi:glycan_comp  ccrdf:NAG ;   gpi:partner_comp ccrdf:BMA ;
    gpi:glycan_auth_asym_id "B" ;  gpi:partner_auth_asym_id "B" ;
    gpi:glycan_auth_seq_id  "2" ;  gpi:partner_auth_seq_id  "3" ;
    sio:SIO_000216 [ a gpi:InteratomicDistance ; rdfs:label "interatomic distance"@en ;
                     sio:SIO_000300 2.582 ; sio:SIO_000221 obo:UO_0000019 ] ;
    dcterms:license <http://creativecommons.org/licenses/by/4.0/> .
```

## The entry and its links

Each PDB entry with interactions has one `gpi:InteractionEntry`. GPI also
repeats what TCarp says about its own entry, so that the GPI graph loaded on its
own can be found by PDB ID and joins TCarp when both are loaded:

```turtle
<http://glycoinfo.org/pdb/pdb_00001ax1/gpi>
    a gpi:InteractionEntry ;
    dcterms:identifier "pdb_00001ax1.gpi" ;
    rdfs:label "GPI interactions of pdb_00001ax1"@en ;
    gpi:about_entry <http://glycoinfo.org/pdb/pdb_00001ax1> ;
    gpi:has_glycan_entity <http://glycoinfo.org/pdb/pdb_00001ax1/gpi/entity/2> ;
    rdfs:seeAlso <http://identifiers.org/pdb/1AX1> ;
    void:inDataset <http://glycoinfo.org/gpi/dataset> .

<http://glycoinfo.org/pdb/pdb_00001ax1>
    a tcarp:TCarpEntry ;
    dcterms:identifier "pdb_00001ax1" ;
    skos:altLabel "1AX1" ;
    rdfs:seeAlso <http://identifiers.org/pdb/1AX1> .
```

Every resource GPI mints -- entry, glycan entity, profile, interaction,
residue summary, figure, activity -- has exactly one `dcterms:identifier` and
one English `rdfs:label` (DBCLS RDFizing guidelines 1.2.2 and 1.2.3); the
4-character PDB ID is a `skos:altLabel`, not a second identifier.

Links into wwPDB/RDF (`gpi:has_entity`, the atoms) use the form TCarp uses,
with the extended ID (`https://rdf.wwpdb.org/pdb/pdb_00001ax1/entity/2`), so
that GPI and TCarp join. wwPDB/RDF itself writes the 4-character ID
(`https://rdf.wwpdb.org/pdb/1AX1/entity/2`); GPI will follow TCarp if TCarp
changes its form.

## The two sides

Every interaction has one glycan side and one partner side, whatever the
partner is.

| the glycan side | the other side | what the other side is |
|---|---|---|
| `gpi:glycan_atom` | `gpi:partner_atom` | always present |
| | `gpi:protein_atom` | a protein residue |
| | `gpi:metal_atom` | a metal ion |
| | `gpi:partner_glycan_atom` | another saccharide residue |
| `gpi:glycan_comp` | `gpi:partner_comp` | chemical component |
| `gpi:glycan_role` | `gpi:partner_role` | donor, acceptor, cation, anion, C-H, ring |
| `gpi:glycan_auth_asym_id` | `gpi:partner_auth_asym_id` | author chain |
| `gpi:glycan_auth_seq_id` | `gpi:partner_auth_seq_id` | author residue number |
| `gpi:glycan_ins_code` | `gpi:partner_ins_code` | insertion code, when there is one |
| | `gpi:partner_label_asym_id`, `gpi:partner_label_seq_id` | mmCIF label ids |

`gpi:protein_atom`, `gpi:metal_atom` and `gpi:partner_glycan_atom` are
subproperties of `gpi:partner_atom`. Before 0.3 there was only a `protein_*`
set and it also carried metal ions.

## Sample queries

**Every hydrogen bond between a glycan and a protein, with the distance.**

```sparql
PREFIX gpi: <http://glyconavi.org/ontology/gpi#>
PREFIX sio: <http://semanticscience.org/resource/>
SELECT ?entry ?glycan ?protein ?distance WHERE {
  ?i a gpi:HydrogenBond , gpi:GlycanProteinInteraction ;
     gpi:glycan_comp ?glycan ; gpi:partner_comp ?protein ;
     sio:SIO_000216 [ a gpi:InteratomicDistance ; sio:SIO_000300 ?distance ] .
  ?profile gpi:has_interaction ?i ; gpi:of_glycan_entity/gpi:about_entry ?entry .
}
```

**Which sugars hold a glycan together: hydrogen bonds between its own
residues, in every entry.**

```sparql
SELECT ?entry ?a ?b (COUNT(*) AS ?bonds) WHERE {
  ?i a gpi:HydrogenBond , gpi:GlycanGlycanInteraction ;
     gpi:glycan_comp ?a ; gpi:partner_comp ?b .
  ?profile gpi:has_interaction ?i ; gpi:of_glycan_entity/gpi:about_entry ?entry .
}
GROUP BY ?entry ?a ?b ORDER BY DESC(?bonds)
```

**CH-π interactions with an aromatic residue, seen in at least half of the
models of an NMR entry.** The summary carries the frequency; the instances are
reachable from it.

```sparql
SELECT ?summary ?glycan ?aromatic ?frequency WHERE {
  ?summary a gpi:ResidueInteractionSummary , gpi:GlycanProteinInteraction ;
           gpi:interaction_class gpi:CHPiInteraction ;
           gpi:glycan_comp ?glycan ; gpi:partner_comp ?aromatic ;
           gpi:model_frequency ?frequency .
  FILTER (?frequency >= 0.5)
}
```

**Which entries have a glycan chelating a metal.**

```sparql
SELECT DISTINCT ?entry ?metal WHERE {
  ?i a gpi:GlycanMetalInteraction ; gpi:partner_comp ?metal .
  ?profile gpi:has_interaction ?i ; gpi:of_glycan_entity/gpi:about_entry ?entry .
}
```

**Interactions between two different glycan chains of one entry.**

```sparql
SELECT ?entry ?chain ?other (COUNT(*) AS ?n) WHERE {
  ?i a gpi:InterChainInteraction ;
     gpi:glycan_auth_asym_id ?chain ; gpi:partner_auth_asym_id ?other .
  ?profile gpi:has_interaction ?i ; gpi:of_glycan_entity/gpi:about_entry ?entry .
}
GROUP BY ?entry ?chain ?other
```

**What was it computed with.** Every profile carries its provenance, so a
result can be traced to a version of the software and of the mmCIF file.

```sparql
SELECT ?profile ?software ?version ?revision WHERE {
  ?profile a gpi:InteractionProfile ; prov:wasGeneratedBy ?run .
  ?run prov:wasAssociatedWith ?software ; gpi:mmcif_revision_date ?revision .
  ?software pav:version ?version .
}
```

### CH-pi geometry over the whole dataset

`gpi-rdf pack` counts the CH-pi contacts of all entries in bins of the hydrogen to
ring centroid distance (0.1 Å) and the C-H...centroid angle (5°), per sugar and
ring residue, and writes them as `gpi:CHPiGeometryBin` in `chpi-geometry.ttl`
(loaded with the entries). Counting the same from the interactions joins two
measurement nodes for every CH-pi interaction and takes minutes. Only ProLIF's
`CHPi` (not `CHPiRing`, the same contact again) with a protein residue; one
contact per entry, glycan residue, C-H carbon and ring residue, measured in the
first model and altloc that has it.

```sparql
PREFIX gpi: <http://glyconavi.org/ontology/gpi#>
SELECT ?sugar ?residue ?h ?angle ?contacts ?entries WHERE {
  ?b a gpi:CHPiGeometryBin ; gpi:glycan_comp ?sugar ; gpi:partner_comp ?residue ;
     gpi:h_distance_min ?h ; gpi:chpi_angle_min ?angle ;
     gpi:contact_count ?contacts ; gpi:entry_count ?entries .
}
```

### Hydrogen bonds per glycan atom

`gpi-rdf pack` also counts which atom of a sugar makes hydrogen bonds with which
kind of protein residue, and writes one `gpi:HBondAtomCount` per entry, glycan
chain (`label_asym_id`), sugar, glycan atom and partner residue in
`hbond-atoms.ttl` (loaded with the entries). The atom name is otherwise only in
the label of each hydrogen bond, and parsing 640,000 labels and joining them to
TCarp takes minutes. All four ProLIF hydrogen-bond types with a protein residue;
one contact per glycan residue, glycan atom and partner residue, whatever the
models, altlocs, direction and explicit or implicit form. The nodes join TCarp
by entry and chain, like the residue summaries, so the counts can be split by
what the glycan is (attached, ligand, detergent):

```sparql
PREFIX gpi: <http://glyconavi.org/ontology/gpi#>
PREFIX gn:  <http://glyconavi.org/ontology/pdb#>
SELECT ?sugar ?atom ?residue (COUNT(DISTINCT ?e) AS ?entries) (SUM(?n) AS ?contacts) WHERE {
  ?c a gpi:HBondAtomCount ; gpi:about_entry ?e ; gpi:label_asym_id ?asym ;
     gpi:glycan_comp ?sugar ; gpi:glycan_atom_name ?atom ;
     gpi:partner_comp ?residue ; gpi:contact_count ?n .
  FILTER NOT EXISTS {   # ligands only: leave out glycans attached to the protein
    ?e gn:has_PDB_model_glycan ?mg . ?mg gn:has_asym_id ?asym ;
       gn:has_model/gn:has_aglycone_link/gn:has_aglycone_type "polymer" .
  }
}
GROUP BY ?sugar ?atom ?residue
```

## Notes for a querier

- **Ask for both classes.** `?i a gpi:HydrogenBond` alone returns hydrogen
  bonds with proteins, metals and other sugars together.
- **The subclasses matter.** `gpi:GlycanGlycanInteraction` only matches
  directly if the endpoint infers subclasses; without a reasoner, ask for
  `gpi:IntraResidueInteraction`, `gpi:IntraChainInteraction`,
  `gpi:AdjacentResidueInteraction` and `gpi:InterChainInteraction`, or use
  `rdfs:subClassOf*`.
- **An interaction is recorded once.** Between two saccharides the pair is
  written in the direction of the lower atom index, with the role each side has
  in that direction; it is not repeated mirrored.
- **Covalent bonds are not here.** The glycosidic linkages are in TCarp. An
  `gpi:AdjacentResidueInteraction` is what two bonded residues do to each other
  besides being bonded.
- **Van der Waals contacts exist only against proteins and metals.** Inside a
  glycan nearly every unbonded pair of atoms is in van der Waals range, which
  traces the covalent shape rather than saying anything about it, so they are
  not computed there (`--glycan-contacts` turns them on).
