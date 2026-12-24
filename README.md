# gpi-rdf

Glycan interactions of PDB entries as RDF (GPI) for
[GlycoNAVI TCarp](https://glyconavi.org/TCarp/).

For every glycan copy, model and alternate conformer of an entry, the
glycan-enabled [ProLIF](https://github.com/glycoanalysis/ProLIF) fingerprint
gives typed, geometry-based interactions: CH–π, hydrogen bonds, salt bridges,
hydrophobic contacts, π stacking, cation–π, halogen bonds, van der Waals
contacts and metal coordination. The result is written as Turtle that joins
the TCarp graph (same extended PDB IDs and wwPDB/RDF atom IRIs), with 2D
interaction diagrams, residue-level frequencies over models and conformers,
provenance (PROV, PAV) and a SHACL check of every entry.

Each interaction carries **two classes**: what the atoms do (a hydrogen bond,
a CH–π…) and what the two partners are (a protein residue, a metal ion, or
another saccharide — of the same chain, of another chain, or the same residue).
An entry of nothing but sugar therefore has interactions of its own, which is
what holds a glycan in its conformation.

- Vocabulary: `src/gpi_rdf/data/gpi.ttl` (`http://glyconavi.org/ontology/gpi#`, CC0)
- Shapes: `src/gpi_rdf/data/gpi-shapes.ttl`
- **Schema, diagrams and sample SPARQL: [`docs/schema.md`](docs/schema.md)**
- Data license: CC BY 4.0

## Usage

```bash
docker run --rm -v /path/to/entry:/in:ro -v $PWD/out:/out ghcr.io/glycoanalysis/gpi-rdf:0.1.0 \
    entry /in/1ax1.cif.gz --out /out
```

| command | what it does |
|---|---|
| `gpi-rdf entry FILE.cif[.gz] --out OUT` | one entry |
| `gpi-rdf batch --repository REPO --out OUT [--mode update\|all\|ids] [--jobs N]` | entries of a TCarpRDF repository |
| `gpi-rdf batch --files *.cif.gz --out OUT` | any mmCIF files |
| `gpi-rdf pack --out OUT [--jobs N]` | `gpi.tar.gz`, `dataset.ttl` (VoID/DCAT), `gpi.ttl`, `chpi-geometry.ttl` (CH-pi geometry bins of the whole output), `hbond-atoms.ttl` (hydrogen bonds per entry, glycan chain, glycan atom and partner residue) |
| `gpi-rdf stats --out OUT` | counts and sizes |
| `gpi-rdf validate FILE.ttl[.gz]...` | SHACL check |

### Batch over the TCarpRDF repository

`--repository` is TCarpRDF's `repository.path`:

```
mmcif/divided/{ax}/{1ax1}.cif.gz      mmCIF synchronised from PDBj
mmcif/cc/{N}/{NAG}.cif                CCD split per component
added.pdb modified.pdb obsolete.pdb   weekly lists
out/turtle/{code}.ttl.gz              TCarp output (= entries with glycans)
```

- `--mode update` (default): entries in `added.pdb` and `modified.pdb` that
  TCarp converted; entries in `obsolete.pdb` are removed from the output.
- `--mode all`: every entry TCarp converted. `--skip-done` resumes an
  interrupted run.
- `--prune` (with `update` or `all`): also remove the entries TCarp no longer
  has, such as one revised so that it has no glycan any more; `obsolete.pdb`
  does not list those. It compares against all of TCarp's output, and stops
  without removing anything when that would take more than
  `--max-prune-rate` (0.05) of the entries, which means TCarp's output is
  missing rather than the entries gone.
- `--jobs N`: entries processed at the same time, each in its own process with a
  time limit (`--timeout`, default 3600 s); `0` means one per CPU minus one.
- `--crop-after S` (default 300): an entry still running after `S` seconds is
  converted again with the protein cut down to 20 A around the glycan before
  PDBFixer repairs it (`--crop`). On structures where PDBFixer's annealing is
  the cost this turns most of an hour into seconds; `0` turns it off.
- `--no-glycan-glycan`: leave out what the glycan does to itself.
- `--glycan-contacts`: also compute van der Waals and hydrophobic contacts
  between saccharides. Off by default: a glycan is packed densely enough that
  almost every unbonded pair of its atoms is in van der Waals range, so these
  trace its covalent shape instead of saying anything about it (on 1AX1 they
  are 222 of 228 saccharide-to-saccharide hits).
  A crash or a time-out is logged and the batch goes on.
- No network is needed: nonstandard residues are read from `mmcif/cc`.

Output:

```
OUT/turtle/{pdb_00001ax1}.ttl.gz   one gzipped Turtle file per entry
OUT/figures/{pdb_00001ax1}/*.html  2D interaction diagrams
OUT/invalid/                       graphs that failed SHACL (not published)
OUT/manifest.tsv                   status, counts and sizes per entry
OUT/logs/run-*.tsv                 one log per batch run
OUT/chpi-geometry.ttl              CH-pi geometry bins of the whole output (pack)
OUT/geometry/{pdb_00001ax1}.tsv    CH-pi contacts of one entry, read again by pack while its Turtle is unchanged
OUT/hbond-atoms.ttl                hydrogen bonds per entry, glycan chain, glycan atom and partner residue (pack)
OUT/hbond-atoms/{pdb_00001ax1}.tsv the same of one entry, read again by pack while its Turtle is unchanged
```

Statuses: `ok`, `no-interaction` (glycans but no contact with protein),
`no-glycan`, `invalid` (SHACL), `failed`, `timeout`, `no-mmcif`. The batch exits
with 1 when more than `--max-failure-rate` (0.2) of the entries fail. An entry
that had already failed before the run and fails again is counted as `repeated`
as well, and left out of that fraction: a run that only retries known failures
(`--skip-done` after a full run, or a small weekly update) does not fail.

## Reproducibility

- Protein hydrogens come from PDBFixer at pH 7 with a fixed random seed, so the
  explicit hydrogen bonds are the same on every run.
- An entry converted with `--crop` (by itself or after `--crop-after`) may differ
  in a few hydrogen bonds from the same entry converted whole: PDBFixer places
  the protein's rotatable hydrogens from what surrounds them. On 20 entries
  every difference was an `hbond-acceptor`, no other kind of interaction moved
  and no partner was lost. Such entries carry `"protein_cropped": true` in their
  parameters. Entries that finish within `--crop-after` are not cut.
- The image pins ProLIF to a commit (`PROLIF_COMMIT` in the Dockerfile) and the
  conda-forge builds in `docker/conda-lock-linux-64.txt`. The provenance of
  every entry records the gpi-rdf version and the ProLIF commit.

### Updating the image

1. Change `environment.yml` (or `PROLIF_COMMIT`).
2. Build once from `environment.yml` (`micromamba install -f environment.yml`
   in place of the lock file), then export the lock:
   `docker run --rm --entrypoint micromamba IMAGE env export -n base --explicit > docker/conda-lock-linux-64.txt`
3. Bump `__version__` in `src/gpi_rdf/__init__.py`; a `v*` tag publishes
   `ghcr.io/glycoanalysis/gpi-rdf:{version}`.

## Development

```bash
pip install -e ".[test]"   # with openmm, pdbfixer and rdkit from conda-forge
pytest
```

Deployment on the GlycoNAVI servers (a pipeline started after TCarpRDF, the
Virtuoso loader) is kept in a separate, non-public project.

## License

Code: Apache-2.0. Data produced with it at GlycoNAVI: CC BY 4.0. Vocabulary: CC0.
