# Output layout

Everything a run produces lands under the gene folder you passed as
`--output-base`, one directory per event:

```
ENSG00000003989/
├── thoraxe/                  (input, untouched)
└── Shire/
    └── 1/                    the EVENT column of the table names this folder
        ├── parameters.txt
        ├── ases.txt
        ├── candidates_scores.csv   gene-family route only: the ThorAxe
        │                           transcripts ranked against the query found
        │                           inside the alignment
        ├── MSA_input/
        ├── MSA_output/
        └── phylogeny/
```

The intermediate folders — `fastas_for_query/`, `msas_input/`,
`New_alignement/`, `date_a3m/` — are removed at the end of the run. What
remains is what the following describes.

## `parameters.txt`

Every parameter the run was given, written as the flag that sets it, so a
result always carries the settings that produced it. The layout is the same in
both modes; the section that differs is the one that has to: how absences are
called in mode c, how homologues are assigned to a form in mode m. A cassette
run carries no vote section because there is no vote.

```
Shire 1.0.0
Gene: ENSG00000003989
Event: 1
Mode: m (mutually exclusive exons)

Input
  MSA source               --msa_can /tmp/msa_can/0.a3m; --msa_alt /tmp/msa_alt/0.a3m
  CAN query                ENSG00000003989 ENST00000494857/ENST00000522656/...
  ALT query                ENSG00000003989 ENST00000470360/ENST00000908539/...

Homologue filtering
  --filter_evalue          0.0001
  --filter_bit             not set
  --filter_bit_res         not set
  s-exons aligned          donor and acceptor only

Form assignment
  --assign                 vote
  --vote_kl_thr            2.0       minimum KL weight for a column to vote
  --vote_floor             0.2       minimum residue frequency to read a column
  --vote_mincov            0.9       fraction of the voting columns a sequence must read
  --vote_min_agree         2         vote margin, absolute floor
  --vote_agree_frac        0.65      vote margin, fraction of the voting columns

Dating
  --reconstruction_method  hard_dollo
  --timetree_dir           /data/reference/timetree
  --ott_dir                /data/reference/ott3.7
```

The same file for a cassette event keeps `Input`, `Homologue filtering` and
`Dating` identical, replaces the vote section with

```
Absence calling
  --lvl_filter_del         2         sequences matching both flanking s-exons
```

and names the single query `PRESENCE query`.

## `ases.txt`

The event as ThorAxe describes it: the two paths, the s-exons that differ, and
the transcript cluster used as the query of each form.

```
CanonicalPath: 3_4/9_0/27_0
AlternativePath: 3_4/9_1/27_0
CAN : 9_0
ALT : 9_1

transcritID_CAN : ENST00000494857/ENST00000522656/...
transcritID_ALT : ENST00000470360/ENST00000908539/...
```

In mode c the same file names the s-exons of the cassette under `PRESENCE :`.

## `MSA_input/`

One folder per form — `can/` and `alt/` in mode m, `presence/` alone in mode c
— holding the input alignment with each sequence annotated by what the
alignment step made of it:

```
MSA_input/can/
├── msa_annotated.a3m          the input alignment, one annotation per header
├── profile_a3m_to_query.png   bit score per residue over the whole query;
│                           on the --msa route this is the ALT/ABSENCE plot
├── profile_a3m_to_event.png   the same, restricted to the event region
└── info.txt                   gene and transcript of the query
```

A header of `msa_annotated.a3m` carries the header the alignment came with,
then what Shire made of the sequence:

```
>GCA_029619115.1 Clangula:Anatidae:Anseriformes:Aves:Chordata Identity_tot_prot=0.534 status=PRESENCE bit_PRESENCE=43.10 bit_res_PRESENCE=2.873 uid=33dde766
```

| Field | |
|---|---|
| `status` | which profile recruited the sequence: `CAN`, `ALT`, `BOTH`, or `PRESENCE`/`ABSENCE` in mode c. Absent if neither profile did |
| `bit_*`, `bit_res_*` | bit score and bit score per residue against that profile. The profile plots are drawn from these |
| `absence_label` | mode c: which flanking s-exons the absence matched — `M` matched, `G` gap, `X` undetermined, donor then acceptor. Only `ABSENCE_M_M` survives `--lvl_filter_del 2`, but every sequence keeps its label here, which is how you see what the filter dropped |
| `alt_label` | mode m: marks a sequence coming from the ALT side |
| `uid` | hash of the sequence, so a record stays identifiable when an accession appears twice |
| `Identity_tot_prot` | identity to the query over the whole protein. Written only on the gene-family route; an alignment supplied with `--msa` does not get it |

`status` records the recruitment, not the verdict. In mode m a sequence can be
recruited by one profile and still lose the vote; what it was finally assigned
to is which of `CAN_expanded.fasta`, `ALT_expanded.fasta` and `undecided.fasta`
it appears in.

The e-value of the recruitment is deliberately not written here: it is easily
confused with the `--filter-evalue` threshold, which is computed against a
different profile. Read the bit scores instead.

This file can be fed back to Shire as the input alignment of another run, which
is how you change a threshold without searching for homologues again. Its
annotations belong to the run that wrote them, so they are stripped when the
file is staged and written again from the new run — all of them except
`Identity_tot_prot`, which describes the alignment and not the verdict, and
which nothing recomputes on the `--msa` route.

## `MSA_output/`

```
MSA_output/
├── info.txt                          the seed of each form: exon length and flanks added
├── seed/
│   ├── CAN_seed.fasta                ThorAxe seed of the event region, extended
│   ├── CAN_seed_logo.png
│   ├── CAN_seed_distribution.csv     residue frequencies per column
│   ├── seed_KL.csv                   per-column KL weight (mode m). An output,
│   │                                 not an input: the vote recomputes its own
│   ├── MEX.png                       the two seeds side by side (mode m)
│   ├── HMM/
│   │   ├── CAN_seed.hmm            see the note below before reusing it
│   │   └── can/{donor,acceptor}.hmm
│   └── MSA_path_query/can/{donor,acceptor}.fasta
└── expanded/
    ├── CAN_expanded.fasta            the homologues, on the event region
    ├── CAN_expanded_logo.png
    ├── expanded_combined.png
    └── MSA_path_query/
        ├── raw/CAN_raw.fasta         before HMM extension
        ├── raw/undecided.fasta       assigned to neither form (mode m)
        └── can/s_exon_{donor,acceptor}_expanded.fasta
```

`ALT_*` mirrors `CAN_*` in mode m, down to the HMM profiles and the per-s-exon
alignments of the alternative path.

Mode c is smaller. The files are named `PRESENCE_*` and `ABSENCE_*`, the `can/`
folders become `presence/`, and there is no `alt/` side: the absence set is not
a path of its own, only the homologues that failed to align the exon. There is
no `seed_KL.csv`, no `MEX.png` and no `undecided.fasta` either — all three
belong to the vote.

`--all-path` adds one aligned file per s-exon of the canonical path instead of
the two flanks alone; `--all-path-and-filter` adds the unfiltered version of
each and the per-s-exon HMM profiles.

### The seed profile is not rebuilt from the seed FASTA

`seed/CAN_seed.hmm` does not regenerate from the `CAN_seed.fasta` sitting next
to it. The profile is built early, from the concatenated event sequences; the
seed is then re-harmonised and the profile is kept rather than rebuilt. The
folder therefore ships a profile from before the harmonisation beside a FASTA
from after it — a few gaps moved, sometimes one all-gap column more.

Measured over 406 forms with the same HMMER build: 213 profiles identical, 165
differing by more than 1e-3 on an emission, 25 of a different model length. The
recruitment is unaffected, since the profile shipped is the one the run used.
But for any reanalysis, rebuild the profile from the published FASTA rather
than reusing the published `.hmm` as if it were that FASTA's profile.

## `phylogeny/`

```
phylogeny/
├── species_to_ott.csv      one row per species: state, sequence IDs, taxonomy
├── tree.nwk                the reconstruction
├── dating.txt              the answer
├── tree_schema.svg         collapsed drawing of the tree
└── tree_schema_named.svg   the same with internal clades labelled
```

`dating.txt` holds the answer, and its field names follow the reconstruction
method rather than the mode. Under the defaults — `fitch` in mode m, `sankoff`
in mode c — mode m gives the ancestral state and one block per form:

```
Ancestral state: BOTH
Clade ancestral: Gnathostomata
Date ancestral: 462.0 MYA

CAN form
Clade emergence: Gnathostomata
Date emergence: 462.0 MYA

ALT form
Clade emergence: Gnathostomata
Date emergence: 462.0 MYA
```

Under `hard_dollo` the same event is described differently, because the method
answers a different question — which form is ancestral, and when the other one
appeared:

```
Ancestral state: BOTH
Root clade: Cellular organisms
Root age: 4250.0 MYA

Oldest exon: CAN
Derived exon: ALT
Emergence clade: Cellular organisms
Emergence age: 4250.0 MYA

Viral homologs (CAN): none
Viral homologs (ALT): none
```

Viral homologues are listed apart because they are excluded from the dating:
a hit in a virus is more plausibly horizontal transfer than shared ancestry.

In mode c there is one event to date, so one emergence block and no form name.

One field there does not mean what it says. Under `hard_dollo`, `Ancestral
state:` is written as `Absence` unconditionally, whereas the root is one of the
candidate gain branches: when it wins, every node of the tree is reconstructed
as present and the field contradicts `tree.nwk`. On the thirteen published
insertion/deletion events the root is the gain branch in eight of them — and
one of those, ENSG00000006283, has 732 internal nodes in state PRESENCE and
none in ABSENCE beside a `dating.txt` that reads `Ancestral state: Absence`.
`Clade ancestral` equal to `Clade emergence` is the tell.

Anything that parses these files has to accept both spellings. The repository's
own `make_simple_trees_asis.py` does.

`tree.nwk` is Newick with the inferred state on every node:

```
(Callorhinchus:0[&&NHX:Presence=PRESENCE],Callorhinchus:0[&&NHX:Presence=PRESENCE])Callorhinchidae:413.137[&&NHX:Presence=PRESENCE]
```

There is no `date` attribute, and what the branch lengths mean depends on the
reconstruction method.

Under `hard_dollo` or `pastml` the tree is a chronogram: the lengths are time
in million years, a node's age is the root age minus the lengths down to it,
and the root age is the one `dating.txt` reports. It is built so that every
named clade of the human backbone lands on its canonical age — the table
described in [reference-data.md](reference-data.md) — so the two files agree by
construction. On the published micro-exon runs, 204 of 205 such nodes sit on
the canonical value to within 0.6 Ma.

Under the defaults, `sankoff` and `fitch`, the tree is the taxonomy tree and
its lengths carry no time at all: you will see small integers. The age in
`dating.txt` is still a real age — it is read from the clade name, not from the
tree — but do not try to recover it from this file.

The root carries no name: ETE3 does not write one, even though the root is
named in the tree the pipeline held in memory. Do not read a root name out of
these files — a fallback labelling hands you an arbitrary descendant. Compare
leaf sets, or take the clade from `dating.txt`.

`species_to_ott.csv` is tab-separated despite its name. Its columns are
`Species`, `Presence`, `GeneIDs_ALT`, `GeneIDs_CAN`, `full_taxonomy`, `OTT ID`,
`taxo_otol` and `NCBI` — ALT before CAN — with `PRESENCE`/`ABSENCE` substituted
for `CAN`/`ALT` in mode c, in the values and in the two column names.
`full_taxonomy` is the lineage read in the MSA header, `Unknown` for a
ColabFold sequence. A row without an `OTT ID` is not in the tree: a virus, or a
name Open Tree does not know.
