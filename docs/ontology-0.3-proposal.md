# GPI ontology 0.3 — proposal

**Implemented.** This is the design note; [`schema.md`](schema.md) is what the
data actually looks like, and the two are best read in that order. Kept for the
reasoning, and for what was decided against.

Two things changed while building it:

- The `protein_*` properties that describe the *residue* on the other side
  (`protein_comp`, `protein_auth_seq_id`, …) were dropped rather than kept as
  subproperties of `partner_*`. One set of properties describes the other side,
  and what that side is comes from the context class and from which subproperty
  of `gpi:partner_atom` carries the atoms. `gpi:protein_atom` stays.
- `rdfs:domain` is **not** declared on a property that an interaction and a
  residue summary both use. Declaring it makes RDFS inference type every
  summary as an interaction — and `gpi:label_asym_id` made it a profile — after
  which the SHACL shape of that class rejects it. §3 asked for domains on
  everything; that was wrong.

Revised against the [DBCLS RDFizing DB guidelines](https://github.com/dbcls/rdfizing-db-guidelines/blob/master/dbcls-rdfizing-db-guidelines-ja.md).
The first draft of this document put the kind of interaction into the IRI path;
that is withdrawn. §2 says why, and the IRIs do not change at all.

## 0. What has to change

0.2.0 describes one thing: a non-covalent interaction between a glycan residue
and a protein residue. Two requests do not fit inside it.

1. A metal ion is not a protein, but `gpi:protein_atom` already carries both.
   Its own comment admits it: *"Protein heavy atom (or metal ion)"*. A query for
   protein contacts silently returns calcium chelation as well.
2. Interactions between saccharides are to be recorded: between residues of one
   glycan chain (including residues joined by a glycosidic bond), between
   separate chains, and inside a single residue. The covalent bond itself is not
   an interaction and is left out; everything non-covalent is kept, adjacent
   residues included — those contacts are what hold a glycan in its conformation.

## 1. Meaning goes in rdf:type

Guideline 1.2.1: *a resource is defined as an instance of an ontology class*,
and that is what makes it machine-readable and efficient to query.

An interaction has a **type** (how the atoms interact) and a **context** (what
the two partners are). They are independent: a hydrogen bond is the same
geometry whether the acceptor is a protein carbonyl or the ring oxygen of the
next sugar. 0.2.0 has classes for the type only, and leaves the context to be
inferred from which predicate happens to be present.

Making a class for every combination (`GlycanProteinHydrogenBond`,
`GlycanGlycanHydrogenBond`, …) multiplies 9 types by 5 contexts into 45 classes
that say nothing a pair of classes does not. So: **two hierarchies, and every
interaction is an instance of one class from each.**

```
gpi:Interaction                          (new top class)
└─ gpi:NoncovalentInteraction            (everything computed today)
```

### Axis 1 — type (unchanged from 0.2.0)

```
gpi:NoncovalentInteraction
├─ gpi:HydrogenBond            ├─ gpi:CationPiInteraction
├─ gpi:CHPiInteraction         ├─ gpi:HalogenBond
├─ gpi:SaltBridge              ├─ gpi:VanDerWaalsContact
├─ gpi:HydrophobicContact      └─ gpi:MetalCoordination
└─ gpi:PiStacking
   ├─ gpi:FaceToFacePiStacking
   └─ gpi:EdgeToFacePiStacking
```

### Axis 2 — context (new)

```
gpi:InteractionContext                   (abstract; no direct instances)
├─ gpi:GlycanProteinInteraction          glycan ↔ amino-acid residue
├─ gpi:GlycanMetalInteraction            glycan ↔ metal ion
└─ gpi:GlycanGlycanInteraction           glycan ↔ glycan
   ├─ gpi:IntraResidueInteraction        inside one saccharide residue
   ├─ gpi:IntraChainInteraction          two residues of one glycan chain
   │  └─ gpi:AdjacentResidueInteraction  the two are glycosidically linked
   └─ gpi:InterChainInteraction          residues of two different chains
```

`gpi:AdjacentResidueInteraction` is a subclass, not an exclusion. Only the
covalent bond itself is dropped, by discarding any candidate whose two atoms
are bonded to each other.

A node then reads:

```turtle
<…/interaction/hbond-acceptor/4821_4807>
    a gpi:HydrogenBond , gpi:AdjacentResidueInteraction ;
    rdfs:label "hbond-acceptor NAG C3 O3 - BMA C4 O5" ;
    gpi:glycan_atom          <https://rdf.wwpdb.org/pdb/pdb_00001ax1/atom_site/4821> ;
    gpi:partner_glycan_atom  <https://rdf.wwpdb.org/pdb/pdb_00001ax1/atom_site/4807> ;
    gpi:glycan_role  gpi:Acceptor ;
    gpi:partner_role gpi:Donor .
```

Because `gpi:AdjacentResidueInteraction rdfs:subClassOf gpi:IntraChainInteraction
rdfs:subClassOf gpi:GlycanGlycanInteraction`, a query for any level finds it
with an RDFS reasoner, and without one the two levels can be asked for
explicitly. `?i a gpi:HydrogenBond, gpi:GlycanProteinInteraction` is an exact
filter for the 0.2.0 meaning, with no predicate named.

Both axes are plain `rdf:type`, not a `gpi:context` property pointing at a
class: guideline 1.2.1 also warns against a resource that is a class and an
instance at once, and types avoid that.

## 2. IRIs do not change

The first draft proposed `…/interaction/{context}/{type}/{ids}`. Withdrawn.

Guideline 1.1.2 asks that the identifying ID sit at the end of the IRI, and
1.2.1 is explicit that what a resource *means* belongs in `rdf:type`. An IRI
is an identifier; it has to be unique and stable, not self-describing. The
existing shape already is both:

```
{profile}/interaction/{type-slug}/{glycan atom ids}_{partner atom ids}
```

The context adds nothing to uniqueness, because the partner atom ids already
determine it — an atom is in a protein residue, a metal ion or a saccharide,
and cannot be two of them. Putting it in the path would also make the IRI
depend on bond perception for `AdjacentResidueInteraction`, so re-running the
software could move a resource that had not changed.

So **every 0.2.0 IRI stays valid**, and the glycan–glycan interactions take
IRIs of the same shape. This is the main change from the first draft: there is
no break for anyone already querying the dataset.

The only data change to an existing node: a metal interaction keeps its IRI but
its partner moves from `gpi:protein_atom` to `gpi:metal_atom`, which is the
correction asked for.

## 3. Participants

`gpi:protein_atom` goes back to meaning a protein atom and nothing else. A
generic superproperty carries whatever the partner is, with one subproperty per
context, so both the general and the specific question are one triple away.

```turtle
gpi:participating_atom a owl:ObjectProperty ;
    rdfs:subPropertyOf sio:SIO_000132 ;      # has participant
    rdfs:domain gpi:Interaction ;
    skos:definition "An atom of the structure taking part in the interaction."@en .

gpi:glycan_atom  rdfs:subPropertyOf gpi:participating_atom .   # the profile's own chain
gpi:partner_atom rdfs:subPropertyOf gpi:participating_atom .   # the other side
gpi:protein_atom rdfs:subPropertyOf gpi:partner_atom .         # protein only (narrowed)
gpi:metal_atom   rdfs:subPropertyOf gpi:partner_atom .         # metal ion        (new)
gpi:partner_glycan_atom rdfs:subPropertyOf gpi:partner_atom .  # saccharide       (new)
```

The same shape for the residue descriptors that exist today only as
`protein_*`: `gpi:partner_comp`, `gpi:partner_auth_asym_id`,
`gpi:partner_auth_seq_id`, `gpi:partner_ins_code`, `gpi:partner_label_asym_id`
and `gpi:partner_label_seq_id`, each with `gpi:protein_*` as a subproperty.
Every new property gets `rdfs:domain`, `rdfs:range` and a `skos:definition`
(guidelines 1.3.3, 1.3.4), which several 0.2.0 properties still lack —
`gpi:glycan_comp`, `gpi:label_asym_id` and the `*_auth_*` ones have no domain.
Worth fixing in the same pass.

Every interaction keeps exactly one `gpi:glycan_atom` set and one
`gpi:partner_atom` set, whatever the context. Nothing that queries
`gpi:protein_atom` breaks; it simply stops returning metal ions.

**Direction.** `gpi:glycan_role` says what the glycan does (donor, acceptor,
cation, ring). When both sides are saccharide one role is not enough, so
`gpi:partner_role` is added for the other side.

**Which side is "the glycan".** A glycan–glycan interaction is symmetric, and an
`InteractionProfile` is per (entity, `label_asym_id`). The side belonging to the
profile's own chain is `gpi:glycan_atom`; the other is the partner. Between two
chains the interaction is recorded once in each profile, mirrored. Inside one
chain it is recorded once, the two atoms ordered by `atom_site` id so the pair
is not written twice.

## 4. Summaries

`gpi:ResidueInteractionSummary` aggregates (glycan residue, protein residue,
type) over models and conformers. It gains the same context class and the same
`partner_*` descriptors; `gpi:interaction_class` keeps pointing at the type
class. Its IRI shape is unchanged for the same reason as §2.

## 5. SHACL

`gpish:Interaction` requires `gpi:protein_atom` on every interaction today, so
glycan–glycan nodes would all fail and land in `invalid/`. Changes:

- require `gpi:partner_atom` ≥ 1 and `gpi:partner_comp` = 1 instead of the
  `protein_*` ones;
- require exactly one context class, `sh:xone` over the five leaves;
- keep the `protein_*` shapes, conditioned on `gpi:GlycanProteinInteraction`;
- `gpi:MetalCoordination` ⇔ `gpi:GlycanMetalInteraction`, and it must carry
  `gpi:metal_atom`;
- `gpi:IntraResidueInteraction` must have the same `partner_auth_asym_id` and
  `partner_auth_seq_id` as the glycan side; `gpi:InterChainInteraction` must
  differ in `label_asym_id`.

The last two are the useful ones: they make the context class checkable against
the data rather than taken on trust.

## 6. Mappings to existing vocabularies

Guideline 1.3.1 asks for existing ontologies first. Checked against the current
SIO release:

- `sio:SIO_010005` *weak submolecular component* — the 0.2.0 `skos:broadMatch`
  on `gpi:NoncovalentInteraction` **is right**: SIO puts `SIO_010033` (hydrogen
  bond), `SIO_010504` (van der Waals) and `SIO_010496` (ionic interaction)
  under it. Keep it.
- `sio:SIO_010013` *chemical interaction* is the same idea seen as a process
  (under `SIO_000593` *interacting*). Worth adding as `skos:relatedMatch` on
  `gpi:Interaction`, not as the broader term, so the two views stay distinct.
- SIO has no intramolecular/intermolecular pair, and no glycan-specific
  interaction classes, so the context axis has to be local. The leaves should
  still be given `skos:definition` and, where one is found in VariO or NCIT, a
  `skos:closeMatch` — to be checked term by term, not guessed.

## 7. Points to settle

**7.1 Volume.** `gpi:VanDerWaalsContact` is the practical risk. The 0.1.2 run
produced 1.64M interactions from 23,479 entries, glycan–protein only. Within a
glycan every pair of residues in contact is also in van der Waals range, and an
intra-residue pass adds every atom pair inside each ring. On the median glycan
(116 atoms, 4 residues) that is already comparable to the whole glycan–protein
set; on 21NR (19,988 atoms) nothing bounds it.

Suggestion: compute the glycan–glycan axis with the specific types only —
hydrogen bond, salt bridge, CH-π, π-stacking, cation-π, halogen bond — and leave
`VdWContact` and `Hydrophobic` to the glycan–protein axis, behind a flag. To be
measured on a few entries before it is settled, not decided on this paragraph.

**7.2 `https://` IRIs.** Guideline 1.2.9 says not to use `https://` IRIs,
because the same resource written twice under two schemes does not join. The
atom and chemical-component IRIs here are `https://rdf.wwpdb.org/…`. Checked:
wwPDB's own RDF publishes `https://rdf.wwpdb.org/…` in its data, so matching it
is what keeps the join; following the guideline here would break the very link
it exists to protect. The GlycoNAVI/TCarp side is `http://glycoinfo.org/…` and
already follows it. Deliberate deviation — worth stating in the dataset
description rather than leaving a reader to wonder.

**7.3 `dcterms:identifier` on interactions.** Guideline 1.2.3 asks for an ID
string on the main resources. `GlycanEntity` and `InteractionProfile` have one;
interaction nodes do not. At 1.6M nodes and growing, adding one is a measurable
cost for a string that is the tail of the IRI. Proposal: leave it, since an
interaction is not a resource a person looks up by ID. Flagged because it is a
conscious departure.

**7.4 Not in this proposal.** Guideline 1.4.3 and 1.4.4 ask for a schema diagram
and sample SPARQL. Neither exists. With two class axes they stop being a nicety:
a reader cannot guess from the Turtle that every interaction carries one class
from each hierarchy. They should ship with 0.3.

## 8. What changes in the code

| file | change |
|---|---|
| `data/gpi.ttl` | the context hierarchy, the participant properties, `partner_role`, domain/range and definitions for the properties that lack them |
| `data/gpi-shapes.ttl` | partner shapes, context cardinality, the consistency checks |
| `convert.py` | `fp.generate(glycan, glycan)`, drop bonded atom pairs, deduplicate, context class per pair, `metal_atom` for ions |
| `pack.py` | dataset description: new vocabulary version |
| `README.md` | schema diagram and sample queries (§7.4) |
| `tests/` | one entry per context; the SHACL consistency checks |

Version: 0.3.0 of the vocabulary, 0.2.0 of `gpi-rdf`. The IRIs do not change,
but the metal interactions change predicate, so it is not a patch release.
