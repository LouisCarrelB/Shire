# Running Shire

## The two calls

Shire takes the homologue alignment as an input, so a run is split around the
search.

```bash
shire prepare \
    --subset genes.txt \
    --table events.csv \
    --mode m \
    --output-base /data/ENSG00000003989
```

`prepare` reads the event out of ThorAxe, writes `Shire/<event>/ases.txt`
describing it, resolves the query transcript of each form and writes its
sequence:

```
/data/ENSG00000003989/Shire/1/fastas_for_query/can/transcript.fasta
/data/ENSG00000003989/Shire/1/fastas_for_query/alt/transcript.fasta
```

Build one alignment per query. `tools/colabfold_msa.sh` wraps the
`colabfold_search` call we used, but any homologue search does, as long as the
alignment starts with the query sequence.

```bash
shire run \
    --subset genes.txt \
    --table events.csv \
    --mode m \
    --output-base /data/ENSG00000003989 \
    --msa can=/tmp/msa_can/0.a3m \
    --msa alt=/tmp/msa_alt/0.a3m \
    --timetree-dir /data/reference/timetree \
    --reconstruction-method hard_dollo \
    --filter-evalue 1e-4
```

In mode c there is one query, so one `--msa can=...`.

Shire refuses an alignment whose first sequence is not the query of that label.
In mode m this is what catches the CAN and ALT alignments being swapped, a
mistake that otherwise runs to completion and reports the two forms the wrong
way round. `--allow-query-mismatch` on `stage_msa.py` exists for the case where
you trimmed the query yourself and know what you are doing.

## A gene-family alignment instead

If you already have one alignment covering several transcripts of the family —
an orthology-based MSA rather than a per-query search — put it in the gene
folder and pass that folder:

```bash
shire run ... --msa-input-path /data/ENSG00000004487
```

The folder must be named after the gene and hold one `.fas`, `.fasta`, `.fa` or
`.a3m` at its root. `thoraxe.fa` is ignored; beyond that, if several files
match, the first is taken by extension — `.fas`, then `.fasta`, `.fa`, `.a3m` —
and alphabetically within an extension. Keep one file there rather than relying
on that order. The query is identified inside the alignment by
edit distance against the ThorAxe transcript sequences, and the pipeline stops
if the closest one is further than 35 substitutions away rather than carrying
on with a query that does not belong to the gene. This route provides a single alignment, so it is mode c only: a single query
cannot be split between two forms, and `--mode m` with `--msa-input-path` is
refused rather than run without a vote.

## One gene at a time

`--output-base` is the gene folder itself, the one that holds `thoraxe/`, and
every step verifies that its name matches the gene being processed. To process
many genes, run one Nextflow execution per gene — on SLURM, an array over a
list of gene IDs, as below. Add `--profile slurm` if you want Nextflow to submit
each step of each gene as its own job rather than running them inside the
array task.

## The same thing on a cluster

Three array jobs over the same list of genes: prepare, search, run. The first
and the third are cheap; the second is where the time goes.

```bash
# genes.txt holds one gene ID per line
GENE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" genes.txt)
EVENT=1
BASE=/data/${GENE}
printf '%s\n' "$GENE" > "$TMPDIR/subset.txt"

# job 1
shire prepare --subset "$TMPDIR/subset.txt" --table events.csv --mode m \
              --output-base "$BASE"

# job 2
Q=$BASE/Shire/$EVENT/fastas_for_query
for L in can alt; do
  tools/colabfold_msa.sh "$Q/$L/transcript.fasta" "/msa/$GENE/$L"
done

# job 3
shire run --subset "$TMPDIR/subset.txt" --table events.csv --mode m \
          --output-base "$BASE" \
          --msa can="/msa/$GENE/can/0.a3m" \
          --msa alt="/msa/$GENE/alt/0.a3m" \
          --timetree-dir /data/reference/timetree \
          --reconstruction-method hard_dollo --filter-evalue 1e-4
```

Keeping the alignments outside the gene folder, as `/msa/<gene>/<form>/0.a3m`
above, means a change of threshold or of vote setting only replays job 3.

## Restarting part way

`--start-from` re-enters the workflow further down, reusing what is already in
the event folder:

| Value | Starts at | Needs |
|---|---|---|
| `full` (default) | the beginning | the ThorAxe tables |
| `transcripts` | same as `full` | |
| `align` | the alignment step | `msas_input/<label>/0.a3m` and `info.txt` |
| `dates` | the dating step | `New_alignement/exclusif_paths/can_ali.fasta` and the seeds |

`align` is the one to reach for when you are tuning the vote or the e-value:
the homologue search and its alignment are the expensive parts and neither
depends on those thresholds. Nextflow's own `-resume` works as usual, through
`--nextflow-args` or by passing `--resume`.

`--no-run-noncritical` is more destructive than it sounds, and so is
`--start-from dates`: both skip `ANNOTATE_A3M` and `MSA_ENTROPY`, and those two
steps are the only writers of several standard outputs. You lose
`msa_annotated.a3m`'s annotations (the file comes out as the raw input
alignment, with no `status`, no bit scores), `profile_a3m_to_event.png`, every
`*_seed_logo.png` and `*_expanded_logo.png`, `*_seed_distribution.csv`,
`seed_KL.csv`, `MEX.png` and `expanded_combined.png`. The dating is unaffected
— nothing downstream reads them — but the result folder is no longer the one
[outputs.md](outputs.md) describes.

## When an event fails

A failure in the first step — no query close enough in the alignment, an input
alignment matching the wrong path of a cassette event — writes `error.txt` in
the event folder, keeps `ases.txt` and `MSA_input/`, cleans the rest away, and
stops the run. That step is set to `terminate` on purpose: it fails on an input
problem, which is worth seeing rather than skipping past, and it lets a
wrapper script retry a job that died for an unrelated reason.

Later steps are set to `ignore`: an event whose alignment or dating fails
leaves the other events of the gene to finish, and shows up as a folder without
`phylogeny/`. Reading `error.txt`, or looking for the missing `phylogeny/`,
saves re-running the gene to find out what happened.
