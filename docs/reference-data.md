# Reference data

The dating step needs public datasets that are far too large to ship with the
code, and benefits from one that you build once.

## Open Tree of Life taxonomy — required

Used to resolve the species names found in the alignment into a taxonomy, and
to build the tree the reconstruction runs on. Download a taxonomy release from
<https://tree.opentreeoflife.org/about/taxonomy-version> and unpack it. Only
two files are read:

```
ott3.7/
├── taxonomy.tsv
└── synonyms.tsv
```

Point Shire at the folder with `--ott-dir`, or set `SHIRE_OTT_DIR`. If you keep
it under `<timetree-dir>/ott_data/`, Shire finds it there on its own and says
which release it picked.

The published runs used OTT 3.7 (`version.txt`: `3.7draft2`). A different
release changes which species resolve and which do not, so it is part of what
you record when you report a date.

## TimeTree — required for `hard_dollo` and `pastml`

Builds the dated tree those two methods run on. `hard_dollo` is the default in
mode c: without the TimeTree files, and with no method asked for, a skipped exon
is dated with `sankoff` instead, with a warning. Asking for `hard_dollo` or
`pastml` by name without them is an error. `sankoff` and `fitch` still report a
clade and an age.

Where an age comes from is worth being clear about, because every age Shire
reports is read on one single scale.

A clade on the human backbone is dated from a table built into
`date_by_two_msa.py` (`_HUMAN_LINEAGE_AGES`: Bilateria 708 Ma, Chordata 588,
Vertebrata 563, Gnathostomata 462, up to `cellular_organisms` at 4250), taken
from the TimeTree *Homo sapiens* timeline. Any other clade is dated from the
TimeTree release you supply. The age is always read by clade name, never from
the depth of the gene tree, which is partly interpolated and produces
artefacts. The chronogram is then rebuilt so that the backbone nodes sit
exactly on their table value, which is why `tree.nwk` and `dating.txt` agree.

The consequence for anyone comparing Shire dates against another source: the
deep nodes are where age scales disagree most. Two readings of the same
reference can put a clade like Bilateria more than a hundred million years
apart, while agreeing to within a couple of million years inside the
vertebrates. Check which scale the other number is on before reading a
difference as a result.

These files are read:

```
tree_of_life/
├── Time_tree/
│   ├── TimeTree v5 Final.nwk
│   └── TTOL v5.1 Species Tree - Internal NCBI ID Labelled.nwk
└── ncbi_taxonomy/
    ├── names.dmp
    ├── nodes.dmp       for a ColabFold MSA
    └── merged.dmp      for a ColabFold MSA
```

The two Newick files come from <https://timetree.org> (TimeTree v5 and the
TTOL v5.1 species tree with internal NCBI identifiers); the three `.dmp` files
are from the NCBI taxonomy dump,
<https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz>. Pass the directory
with `--timetree-dir`.

## NCBI taxonomy — required for a ColabFold MSA

A ColabFold sequence comes with an accession and no lineage. Shire reads the
NCBI taxid of the accession along with its species name, and takes the lineage
from the three files above. It is used twice.

It tells homonyms apart. *Eutheria* is a clade of mammals and a genus of
beetles: the name alone does not say which of the two Open Tree entries is
meant, and the wrong one moves the root of the tree.

It tells an organism from what is not one. UniRef names a sequence shared by
several species after their common ancestor, so a sequence can be labelled
*Bilateria* or *Bovinae*. Others come from metagenomes, unnamed prokaryotes or
symbionts. All of these are left out of the dating, and the log says how many.
Viruses are listed in `species_to_ott.csv` under their full name, without a
position in the tree.

If the files are missing, Shire stops: names resolved without a lineage give a
wrong tree without any error. An MSA that carries its lineages in the headers
does not need them.

## Species of a ColabFold accession — optional

Sequences coming out of a ColabFold search are named by UniRef accession, and
the species has to be recovered from it. By default that is a network lookup
against UniProt and EBI: it works, it is slow, and it needs the compute nodes
to have outbound access.

`tools/build_uniref_species_db.py` turns the ColabFold header files
(`uniref30_*_h.tsv`, `colabfold_envdb_*_h.tsv`) into an sqlite table mapping
accession to species and taxid, which makes the lookup instant and offline:

```bash
export COLABFOLD_DB=/path/to/colabfold/databases
export UNIREF_SPECIES_DB=/path/to/uniref_species.sqlite
python tools/build_uniref_species_db.py
```

Then export `UNIREF_SPECIES_DB` when you run Shire. Expect a large file — ours
is 26 GB. Without the variable, Shire says so once and uses the network.

`UNIREF_TAX_MODE=api` forces the network path even when the database is
present. `UNIREF_TAX_NET_FALLBACK=1` lets an accession missing from the
database fall back to the network instead of being dropped.
