# Parameters

`parameters.txt`, written next to the results of each event, records what
shapes a result: the alignments and queries used, the homologue filtering, the
form assignment or the absence calling, and the dating. It does not record
where the run read and wrote — `--subset`, `--table`, `--output-base`,
`--start-from`, `--profile`, `--work-dir` — nor `--all-path`, which appears as a
prose line rather than under its flag name.

## Required

| Flag | |
|---|---|
| `--subset` | file listing the gene IDs to process, one per line |
| `--table` | the event table (see below) |
| `--mode` | `c` for a cassette exon, `m` for mutually exclusive exons |
| `--output-base` | the gene folder holding `thoraxe/`; results go inside it |

The event table is a CSV with `ENSG`, `EVENT`, `Locus`, `TranscriptID_CAN` and
`TranscriptID_ALT`. `ENSG` may also be spelled `GeneID` and `Locus` may be
spelled `CO_A`. Only `ENSG` and `EVENT` are mandatory; `EVENT` names the output
folder, so it has to be unique within a gene.

Leaving the two transcript columns empty lets Shire choose: among the
transcripts whose path matches the event it takes the most conserved one,
preferring human. That is convenient for a batch, and it will occasionally pick
a transcript from another species or a different isoform than the one you had
in mind. Filling the columns removes the ambiguity, and it is what we do when a
specific transcript is the point.

## Input alignments

| Flag | |
|---|---|
| `--msa can=FILE` | alignment of the CAN query; the single alignment in mode c |
| `--msa alt=FILE` | alignment of the ALT query, mode m only |
| `--msa-input-path DIR` | gene folder holding one gene-family alignment instead — **mode c only** |

`--msa` and `--msa-input-path` are mutually exclusive, and `--msa-input-path`
is refused in mode m: one alignment carries one query, so the pool could never
be split between the two forms. With `--msa`, the first sequence of each file
must be the query that `shire prepare` wrote.

## Homologue filtering

| Flag | Default | |
|---|---|---|
| `--filter-evalue` | `1e-4` | e-value a homologue must reach on the event region |
| `--filter-bit` | unset | bitscore threshold, applied on top |
| `--filter-bit-res` | unset | per-residue bitscore threshold |
| `--all-path` | off | align every s-exon of the canonical path, not only the flanks |
| `--all-path-and-filter` | off | as above, plus the unfiltered alignments and per-s-exon HMMs |

A second filter sits beside this one and has no flag: in mode m a sequence
whose insertions could not be placed against the seed is dropped whatever its
e-value or bitscore. It is a large effect — on some events it removes most of a
pool — and it applies before the vote, so a sequence missing from
`CAN_expanded.fasta` has not necessarily failed the e-value.

`1e-4` is the default in the sense the Methods use the word, and every
published run was produced with it. `1e-2` is the relaxed value against which
the robustness of the dating was assessed: nine of the thirteen conserved
insertion/deletion origins are stable across that range, and the four that move
are each supported by a single phylogenetically isolated signal.

## Mode c — absence calling

| Flag | Default | |
|---|---|---|
| `--lvl-filter-del` | `2` | which homologues count as an absence |

`2` keeps only homologues matching both flanking s-exons, `1` drops those
matching neither, `0` keeps everything. See
[the modes page](modes.md) for why this is the parameter that moves an
emergence date.

## Mode m — form assignment

| Flag | Default | |
|---|---|---|
| `--assign` | `vote` | `vote`, or `softmax` for the earlier scheme |
| `--vote-kl-thr` | `2.0` | minimum KL weight for a column to vote |
| `--vote-floor` | `0.2` | minimum residue frequency to read a column |
| `--vote-mincov` | `0.9` | fraction of the voting columns a sequence must read |
| `--vote-min-agree` | `2` | vote margin, absolute floor |
| `--vote-agree-frac` | `0.65` | vote margin, as a fraction of the voting columns |

These defaults are the stringent setting. Lowering `--vote-mincov` and
`--vote-agree-frac` to `0.5` gives the looser one: more sequences assigned,
more species in the tree, and more of them assigned on thin evidence. The rule
these five thresholds parametrise is described on
[the modes page](modes.md).

The values above are the stringent setting, the one every published run used.
They are not the only setting that has been tried, and there is no second
canonical one: the sensitivity analyses vary them case by case, and what a
looser coverage does to a date is itself a result to report, not a default.

These five thresholds mask one another. `--vote-mincov` in particular is
largely hidden behind `--vote-agree-frac`: a sequence that reads few columns
rarely reaches the required margin anyway, so lowering the coverage on its own
changes little and the threshold looks inert. Vary them together, and do not
conclude anything about the assignment from moving one axis alone.

## Dating

| Flag | Default | |
|---|---|---|
| `--timetree-dir` | unset | TimeTree release; **required** by `hard_dollo` and `pastml`, which now refuse to run without it rather than falling back. Its `ncbi_taxonomy/` folder is also **required** for a ColabFold MSA |
| `--ott-dir` | `$SHIRE_OTT_DIR`, else beside TimeTree | Open Tree taxonomy |
| `--reconstruction-method` | `hard_dollo` in mode c, `fitch` in mode m | mode c uses `sankoff` when `--timetree-dir` holds no TimeTree tree |

`hard_dollo` allows a form to be gained once and lost any number of times,
which is the assumption we work under for a splicing event; it needs dated
nodes and therefore `--timetree-dir`. Asking for it without a usable one is an
error, not a fallback: silently reconstructing with a different method would
change the published date without anything saying so.

The method also decides the shape of `dating.txt`. `fitch` and `sankoff` write
`Clade ancestral` / `Date ancestral` and one emergence block per form;
`hard_dollo` writes `Root clade` / `Root age` / `Oldest exon` / `Derived exon` /
`Emergence clade` / `Emergence age`. See [outputs.md](outputs.md).

## Execution

| Flag | |
|---|---|
| `--start-from` | `full`, `transcripts`, `align`, `dates` |
| `--profile slurm` | submit each step as a job |
| `--work-dir` | Nextflow work directory (`NXF_WORK`) |
| `--resume` | resume the previous execution |
| `--no-run-noncritical` | skip the A3M annotation and the plots — see [running.md](running.md), it removes standard outputs |
| `--nextflow-args` | passed through to `nextflow` verbatim |
