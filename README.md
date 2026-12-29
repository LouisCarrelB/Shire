# Shire

Shire dates the emergence of an alternative splicing event. You give it a
protein alignment of the homologues of a human transcript and the s-exon
decomposition of the gene produced by
[ThorAxe](https://github.com/PhyloSofS-Team/thoraxe); it decides for every
species in that alignment whether the event is there, and reconstructs on a
dated species tree when it appeared.

Two kinds of events are handled:

- a **cassette exon** — a skipped exon or a micro-exon — which a homologue
  either has or has not (`--mode c`);
- a pair of **mutually exclusive exons**, where every homologue carries one
  form or the other (`--mode m`).

Shire does not search for homologues. The alignment is an input: build it with
ColabFold or anything else, and hand it over.

- [Documentation](https://louiscarrelb.github.io/Shire/)
- [The two modes in detail](docs/modes.md)

## What you need

Per gene, a folder named after the gene and holding the ThorAxe output:

```
ENSG00000003989/
└── thoraxe/
    ├── s_exon_table.csv
    ├── ases_table.csv
    └── path_table.csv
```

A table of the events to process, one line per event:

```csv
ENSG,EVENT,Locus,TranscriptID_CAN,TranscriptID_ALT
ENSG00000003989,1,,ENST00000494857,ENST00000470360
ENSG00000004487,HsaEX0033219,chr1:23066060-23066071,ENST00000356634,
```

`EVENT` names the event and the output folder. `Locus`, when given, points at
the cassette exon and is how an event from an external catalogue (VastDB, for
instance) is located in the ThorAxe decomposition. The two transcript columns
pin the query of each form; leave them empty and Shire picks the most conserved
transcript carrying the right path, which is convenient but not always the
transcript you had in mind.

For the dating step, reference datasets that are too large to ship:
a [TimeTree](https://timetree.org) release, an
[Open Tree of Life](https://tree.opentreeoflife.org/about/taxonomy-version)
taxonomy and, for a ColabFold MSA, the NCBI taxonomy. See [docs/reference-data.md](docs/reference-data.md).

## Installation

```bash
git clone https://github.com/LouisCarrelB/Shire.git
cd Shire
pip install -e .
```

Beside the Python dependencies, Shire calls Nextflow, MAFFT, HMMER 3
(`hmmbuild`, `hmmsearch`, `hmmalign`, `hmmemit`, `hmmstat`) and `hhmake` from
HH-suite:

```bash
conda install -c conda-forge -c bioconda nextflow mafft hmmer hhsuite
```

Full list and version notes: [docs/installation.md](docs/installation.md).

## The two modes

Both modes compare a seed alignment of the event region, taken from ThorAxe, to
the homologues of the query transcript. What differs is what there is to
decide about each homologue.

**`--mode c` — cassette exon.** One query transcript: the one whose path
contains the exon. One input alignment. Each homologue is aligned against the
exon and against its two flanking s-exons. A homologue that aligns the exon is
a *presence*; one that aligns both flanks but not the exon is an *absence*.
Homologues anchored on only one flank, or on neither, are not evidence of
anything and are dropped by default (`--lvl_filter_del 2`). The ancestral
reconstruction then dates the appearance of the exon. Outputs use PRESENCE and
ABSENCE throughout.

**`--mode m` — mutually exclusive exons.** Two query transcripts, one per form,
and therefore two input alignments. A homologue found through one query is
usually found through the other too, so presence is not the question: the
question is which form each homologue carries. That is decided by a vote on the
columns of the seed alignment that actually separate the two forms. A sequence
that does not read enough of those columns, or that reads them without a clear
winner, is left *undecided* rather than forced into a form. Outputs use CAN and
ALT.

The vote has five thresholds and they matter; they are listed in
[docs/parameters.md](docs/parameters.md) and recorded in `parameters.txt` next
to every run's results. The rule itself is described in
[docs/modes.md](docs/modes.md).

## Running

The homologue search sits between two Shire calls.

```bash
# 1. pick the query transcript of each form and write its sequence
shire prepare \
    --subset genes.txt \
    --table events.csv \
    --mode m \
    --output-base /data/ENSG00000003989

# -> /data/ENSG00000003989/Shire/1/fastas_for_query/can/transcript.fasta
# -> /data/ENSG00000003989/Shire/1/fastas_for_query/alt/transcript.fasta

# 2. build one alignment per query, however you like
tools/colabfold_msa.sh .../fastas_for_query/can/transcript.fasta /tmp/msa_can
tools/colabfold_msa.sh .../fastas_for_query/alt/transcript.fasta /tmp/msa_alt

# 3. hand them back
shire run \
    --subset genes.txt \
    --table events.csv \
    --mode m \
    --output-base /data/ENSG00000003989 \
    --msa can=/tmp/msa_can/0.a3m \
    --msa alt=/tmp/msa_alt/0.a3m \
    --timetree-dir /data/reference/timetree \
    --ott-dir /data/reference/ott3.7
```

In mode c there is a single form, so a single `--msa can=...`.

The first sequence of each alignment must be the query that `shire prepare`
wrote. Shire checks this and stops if it does not hold — in mode m that check
is what catches the two alignments being passed the wrong way round, which
otherwise produces a complete, plausible, inverted result.

`--output-base` is the gene folder itself, the one holding `thoraxe/`, and
results are written inside it. One gene per invocation: to process many, run
one job per gene (a SLURM array over a list of gene IDs is what we use), and
add `--profile slurm` so Nextflow submits each step.

If you already have a gene-family alignment covering several transcripts —
an orthology-based MSA, say — pass the gene folder with `--msa-input-path`
instead of `--msa`. The query is then identified inside the alignment by best
match against the ThorAxe transcripts.

## Building the alignments

Shire needs, for each query transcript, an alignment of its homologues across
as many species as possible — that is what the dating is read from, so its
taxonomic reach sets how far back an emergence can be placed.

We used ColabFold's MMseqs2 search, against UniRef30 and the ColabFold
environmental database. `tools/colabfold_msa.sh` is the call, unchanged:

```bash
export COLABFOLD_DB=/path/to/colabfold/databases
tools/colabfold_msa.sh .../fastas_for_query/can/transcript.fasta /msa/gene/can
# -> /msa/gene/can/0.a3m
```

It needs `colabfold_search` on `PATH` and the ColabFold databases on disk, which
is several hundred gigabytes. On a cluster with environment modules, load
colabfold before calling it. The script is a thin wrapper: it checks its
arguments, passes `--db-load-mode=2`, and verifies that `0.a3m` came out.

Nothing ties Shire to ColabFold. A3M and aligned FASTA are both accepted, and
the only requirements are that the first sequence of the file is the query
`shire prepare` wrote, and that the sequence headers let the species be
recovered — UniRef accessions, which is what ColabFold returns, or species
names. Accession-to-species resolution goes through the network unless you
build the local table described in
[docs/reference-data.md](docs/reference-data.md).

An alignment produced by an earlier Shire run (`MSA_input/<form>/msa_annotated.a3m`)
can be fed back in to re-run with different thresholds without searching again.
Its headers carry the annotations of that earlier run; Shire strips them when
staging the file, so the values you read afterwards are the current run's.

## Output

Everything lands under the gene folder, one directory per event. For a
mutually exclusive pair:

```
ENSG00000003989/Shire/1/
├── parameters.txt
├── ases.txt
├── MSA_input/
│   ├── can/
│   │   ├── msa_annotated.a3m
│   │   ├── profile_a3m_to_query.png
│   │   ├── profile_a3m_to_event.png
│   │   └── info.txt
│   └── alt/                              same four files
├── MSA_output/
│   ├── info.txt
│   ├── seed/
│   │   ├── CAN_seed.fasta                ThorAxe seed of the event region
│   │   ├── CAN_seed_logo.png
│   │   ├── CAN_seed_distribution.csv     residue frequencies per column
│   │   ├── ALT_seed.fasta                + logo + distribution
│   │   ├── seed_KL.csv                   per-column KL weight: the vote reads this
│   │   ├── MEX.png                       the two seeds side by side
│   │   ├── HMM/
│   │   │   ├── CAN_seed.hmm
│   │   │   ├── ALT_seed.hmm
│   │   │   └── can/ alt/ {donor,acceptor}.hmm
│   │   └── MSA_path_query/can/ alt/ {donor,acceptor}.fasta
│   └── expanded/
│       ├── CAN_expanded.fasta            the homologues, on the event region
│       ├── CAN_expanded_logo.png
│       ├── ALT_expanded.fasta            + logo
│       ├── expanded_combined.png
│       └── MSA_path_query/
│           ├── raw/CAN_raw.fasta         before HMM extension
│           ├── raw/ALT_raw.fasta
│           ├── raw/undecided.fasta       assigned to neither form
│           └── can/ alt/ s_exon_{donor,acceptor}_expanded.fasta
└── phylogeny/
    ├── species_to_ott.csv
    ├── tree.nwk
    ├── dating.txt
    ├── tree_schema.svg
    └── tree_schema_named.svg
```

A cassette event gives the same shape with one form instead of two: `PRESENCE_*`
and `ABSENCE_*` in place of `CAN_*` and `ALT_*`, `MSA_input/presence/` alone,
and no `seed_KL.csv`, `MEX.png` or `undecided.fasta` — those three belong to the
vote.

`phylogeny/dating.txt` is the answer. Its shape follows the reconstruction
method, not the mode. With `fitch`, the default in mode m, it reads:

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

In mode m, `--reconstruction-method hard_dollo` names the fields differently,
because the question it answers is different: one form is ancestral and the
other is the one that emerged.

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

In mode c, where `hard_dollo` is the default, there is one event to date, so one
emergence block and no form name. Watch out for `Ancestral state:` under
`hard_dollo`: it is written as `Absence` unconditionally, while the root is
itself a candidate gain branch, so the field contradicts the reconstruction
whenever the root wins — which it does in eight of the thirteen published
insertion/deletion events. `Clade ancestral` equal to `Clade emergence` is the
tell; `tree.nwk` is the authority. The caveat is spelled out in
[docs/outputs.md](docs/outputs.md).

Anything parsing these files has to accept both spellings — the repository's own
`make_simple_trees_asis.py` does.

`parameters.txt` is how the run was configured, flag by flag — the same
sections in both modes, with the vote thresholds only where there is a vote:

```
Shire 1.0.0
Gene: ENSG00000003989
Event: 1
Mode: m (mutually exclusive exons)

Input
  MSA source               --msa_can /msa/gene/can/0.a3m; --msa_alt /msa/gene/alt/0.a3m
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

For a cassette event the vote section is replaced by a single line,
`--lvl_filter_del`, and the query is named `PRESENCE query`. Everything else is
word for word the same.

`MSA_input/<form>/msa_annotated.a3m` is the input alignment with what Shire
made of each sequence written into its header — the file to open when a species
ends up in a state you did not expect.

Mode c, on a gene-family alignment:

```
>query Identity_tot_prot=1.000 uid=c526f8a6
>GCA_029619115.1 Clangula:Anatidae:Anseriformes:Aves:Chordata Identity_tot_prot=0.534 status=PRESENCE bit_PRESENCE=43.10 bit_res_PRESENCE=2.873 uid=33dde766
>SRX399106 Anser:Anatidae:Anseriformes:Aves:Chordata Identity_tot_prot=0.437 status=ABSENCE absence_label=ABSENCE_G_M uid=ab7e9edc
```

Mode m, on a ColabFold alignment — the same fields, one set per form, and no
`Identity_tot_prot` on this route:

```
>UniRef100_A0A8J6LCV6  430  0.417  3.528E-126  0  608  658  1204  1787  1841  status=ALT bit_ALT=62.10 bit_res_ALT=1.194 uid=ba7cd69b
>UniRef100_A0A6B0SH43  505  0.992  1.220E-155  8  423  424  669  1084  1085  status=BOTH bit_CAN=90.00 bit_res_CAN=3.000 bit_ALT=85.20 bit_res_ALT=2.840 uid=e4da8fa1
```

Everything before `status=` is the header the alignment came with, left as it
was. Then:

| Field | |
|---|---|
| `status` | which profile recruited the sequence: `CAN`, `ALT`, `BOTH`, or `PRESENCE`/`ABSENCE` in mode c. A sequence that passed neither has no `status` at all |
| `bit_*`, `bit_res_*` | bit score and bit score per residue against that profile |
| `absence_label` | mode c: which flanking s-exons the absence matched — `M` matched, `G` gap, `X` undetermined, donor then acceptor. Only `ABSENCE_M_M` survives `--lvl_filter_del 2`, but every sequence keeps its label here, which is how you see what the filter dropped |
| `alt_label` | mode m: marks a sequence coming from the ALT side |
| `uid` | hash of the sequence, so a record stays identifiable when an accession appears twice |
| `Identity_tot_prot` | identity to the query over the whole protein. Written only on the gene-family route (`--msa-input-path`); an alignment supplied with `--msa` does not get it |

`status` is the recruitment, not the verdict. In mode m a sequence recruited by
one profile can still lose the vote and end up in `undecided.fasta`; the form it
was finally assigned to is which of `CAN_expanded.fasta` and `ALT_expanded.fasta`
it is in.

The full layout, field by field, is in [docs/outputs.md](docs/outputs.md).

## Reproducing a run

Everything that shapes a result is recorded in `parameters.txt` in the event
folder, flag by flag, including the five vote thresholds in mode m. Two points
that are not parameters:

- run single-threaded. MAFFT is called without a thread setting and its
  multi-threaded path is not deterministic; on more than one core a run
  occasionally ends with an empty alignment folder.
- `--filter-evalue` defaults to `1e-4`, which is what every published run used.
  `1e-2` is the relaxed value of the robustness analysis, not a second default.

## Licence and citation

MIT, see [LICENSE](LICENSE). Shire was written for the PROMISE project; the
method is described in a manuscript in preparation. [CITATION.cff](CITATION.cff)
holds the software citation.
