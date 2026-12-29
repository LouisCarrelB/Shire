# The two modes

`--mode c` and `--mode m` are not two variants of one analysis. They ask
different questions of the homologues, and that difference runs from the number
of alignments you have to supply down to the vocabulary of the output files.

## What the two share

In both cases the event region is taken from ThorAxe: the s-exon or s-exons
that differ between the two paths of the event, plus their two flanking
s-exons. The sequences ThorAxe aligned for those s-exons form the *seed*, which
is extended by up to three residues on each side so that the profile is not
built on a handful of positions.

HMM profiles are built from the seed and searched against the input alignment
of homologues. A homologue that passes `--filter-evalue` on the event region is
kept, and its matching stretch is extracted and realigned. That pool of
extracted regions is what everything downstream reads.

One filter beyond the e-value is worth knowing about, because it has no flag
and it is not small. A sequence whose insertions could not be placed against
the seed is rejected outright, whatever its score. The intent is sound — a
region that cannot be put in register with the seed is not evidence about the
event — but it means a sequence absent from the final pool has not necessarily
failed `--filter-evalue`, and on some events it removes a large share of the
pool.

Then: one row per species, a species tree built from the Open Tree taxonomy and
dated with TimeTree, and an ancestral reconstruction over that tree.

## `--mode c` — cassette exon

A skipped exon, or a micro-exon. One of the two paths of the event contains the
exon, the other does not. The query is the transcript carrying it; it is the
only query, so there is a single input alignment.

Each homologue is searched three times: for the exon, and for each of the two
flanking s-exons. That gives three outcomes.

- The exon is found: **presence**.
- The exon is not found, but both flanks are: **absence**. The homologue covers
  the region and the exon is not in it.
- The exon is not found and a flank is missing: nothing is concluded. The
  sequence may well lack the exon, but it may equally be a partial sequence or
  a divergent region, and an alignment gap is not an absence.

The third case is the one that needs a decision, and `--lvl_filter_del` makes
it. The default, `2`, keeps only homologues matching both flanks, which is the
conservative reading: an absence has to be anchored on both sides to count.
`1` drops only those matching neither flank, `0` keeps everything. Loosening it
adds absences that are mostly missing sequence, and absences at the periphery
of a clade are exactly what pulls an emergence date deeper.

The reconstruction is then a two-state problem over presence and absence.
The default method is `hard_dollo`, which runs on a dated tree and so needs the
TimeTree files under `--timetree-dir`. Without them the event is dated with
`sankoff`, and the log says so. `parameters.txt` records the method used.

In the final outputs the two states are written PRESENCE and ABSENCE — in the
file names, in the FASTA headers, in `tree.nwk` and in `species_to_ott.csv`.
Internally the pipeline calls them CAN and ALT, and the renaming happens once,
at the end, in `reorganize_outputs.py`.

## `--mode m` — mutually exclusive exons

Two exons occupy the same position and a transcript carries one or the other.
There are therefore two queries, one per form, and two input alignments:
`--msa can=...` and `--msa alt=...`.

Presence is not the question here. A homologous protein has the region; the
two searches largely return the same sequences, because a homologue of the CAN
form is also a homologue of the ALT form. The question is which of the two
forms a given homologue carries, and the answer has to come from the residues
themselves.

### The vote

The two seeds are compared column by column. A column where the two forms use
different residues is informative; a column where they agree says nothing. The
informative set **D** is the columns whose Kullback-Leibler weight exceeds
`--vote_kl_thr`.

For a sequence of the pool, each column of D is read as follows. The residue
the sequence carries at that column votes for a form if it is frequent enough
in that form — at least `--vote_floor` — **and** below that floor in the other
one. A residue that is common on both sides, however unequal the frequencies,
is not evidence of belonging to either and does not vote. The column counts as
read if the residue clears the floor in at least one of the two forms.

The sequence is assigned to a form when two conditions hold:

- it reads at least `--vote_mincov` of D;
- the gap between the two vote counts reaches
  `min(|D|, max(--vote_min_agree, round(--vote_agree_frac × |D|)))`.

Otherwise it is **undecided** and goes to `MSA_path_query/raw/undecided.fasta`
rather than into a form. Leaving a sequence out costs a species; putting it in
the wrong form costs an emergence date.

The defaults — 2.0, 0.2, 0.9, 2, 0.65 — are the stringent setting. They are
written to `parameters.txt` for every run, so a result always carries the
thresholds that produced it.

One known rough edge: the coverage requirement is applied as
`ceil(mincov × |D|)`, so `--vote_mincov 0.9` tolerates one unreadable column
when `|D|` is 10 and none when it is 9. The constraint is therefore not quite
even across genes with different numbers of informative columns.

### Three states, not two

A species can appear with CAN, with ALT, or with **BOTH** when sequences of
both forms are found in it. The reconstruction works on that three-state
alphabet.

What `dating.txt` then says depends on the method. Under `fitch`, the default,
it reports an emergence per form: each form emerges at the most recent common
ancestor of the species that carry it, and the form whose ancestor is the root
is the ancestral one. Under `hard_dollo` the two forms are treated as two Dollo
characters with the root in state BOTH, and the file names the older form and
dates the emergence of the other one. The field names differ accordingly — see
[outputs.md](outputs.md).

The default method is `fitch`, with the DELTRAN criterion, which delays
transitions towards the tips. `hard_dollo` has to be asked for by name, with
`--reconstruction-method hard_dollo`; passing `--timetree-dir` on its own does
not select it.

Outputs keep CAN and ALT. There is no presence/absence renaming in mode m,
because nothing here is an absence.

## Choosing

The mode follows the event, not a preference. If the two paths of the event
differ by the inclusion of a stretch that one of them simply lacks, it is a
cassette exon and `--mode c` applies. If they differ by substituting one
stretch for another of comparable length, it is a mutually exclusive pair and
`--mode m` applies. Running a cassette event in mode m would ask the vote to
separate a form from its own absence, and running a mutually exclusive pair in
mode c would record every ALT-carrying homologue as an absence of CAN.
