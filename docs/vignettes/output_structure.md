# Shire Output Structure Vignette

## Target layout

Example based on ENSG00000006283, event 1 (skipped exon, cassette exon = `3_36`):

```text
Shire/
  event_<n>/
    MSA_input/
      can/
        msa_annotated.a3m
        profile_a3m_to_query.png
        profile_a3m_to_event.png
        info.txt
      alt/                          (absent for skipped exon)
        msa_annotated.a3m
        ...
    MSA_output/
      seed/
        CAN_seed.fasta
        CAN_seed_logo.png
        ALT_seed.fasta                    (absent for skipped exon)
        HMM/
          CAN_seed.hmm
          can/
            donor.hmm
            acceptor.hmm
            s_exon_3_36.hmm               (one per canonical path s-exon; only with --all_path_and_filter)
          alt/
            ...                           (absent for skipped exon)
        MSA_path_query/
          can/
            donor.fasta
            acceptor.fasta
            s_exon_3_36.fasta             (ThorAxe seed for the cassette exon; only with --all_path)
      expanded/
        CAN_expanded.fasta
        CAN_expanded_logo.png
        ALT_expanded.fasta
        ALT_expanded_logo.png
        MSA_path_query/
          raw/
            CAN_raw.fasta
            ALT_raw.fasta
          can/
            s_exon_donor_expanded.fasta
            s_exon_acceptor_expanded.fasta
            s_exon_3_36_expanded.fasta    (with --all_path or --all_path_and_filter)
            s_exon_3_36_raw.fasta         (with --all_path_and_filter only)
          alt/
            ...                           (absent for skipped exon)
    phylogeny/
      species_to_ott.csv
      tree.nwk
      dating.txt
      tree.svg
      tree.png
  event_<n+1>/
    ... same structure ...
```

## Run modes

Three run modes control the content of `MSA_path_query/`:

| Mode | Nextflow flag | `s_exon_<id>_expanded.fasta` | `s_exon_<id>_raw.fasta` | per-s-exon HMMs |
|---|---|---|---|---|
| Default | *(none)* | donor + acceptor only | — | — |
| All path | `--all_path` | all canonical s-exons | — | — |
| All path + filter | `--all_path_and_filter` | all canonical s-exons (HMM-filtered) | yes (unfiltered) | yes |

## What each file is for

### `MSA_input/can/` and `MSA_input/alt/`

- `msa_annotated.a3m`: input alignment with event-region annotations.
- `profile_a3m_to_query.png`: coverage profile against the full query sequence.
- `profile_a3m_to_event.png`: coverage profile focused on the event region.
- `info.txt`: run metadata (gene, transcript, CAN/ALT labels).
- `alt/` is absent for skipped exon events.

### `MSA_output/seed/`

- `CAN_seed.fasta`: canonical seed alignment (FASTA).
- `CAN_seed_logo.png`: sequence logo for the canonical seed.
- `ALT_seed.fasta`: alternative seed alignment — absent for skipped exon events.

### `MSA_output/seed/HMM/`

- `CAN_seed.hmm`: HMM profile built from the canonical seed (event region).
- `can/donor.hmm`, `can/acceptor.hmm`: HMM profiles for the flanking s-exons (always present).
- `can/s_exon_<id>.hmm`: one HMM per canonical path s-exon — **only with `--all_path_and_filter`**.
- `alt/`: same structure for the alternative path; absent for skipped exon events.

### `MSA_output/seed/MSA_path_query/can/`

- `donor.fasta`, `acceptor.fasta`: seed alignments for the flanking s-exons.
- `s_exon_<id>.fasta`: original ThorAxe seed MSA for the cassette exon (or each canonical s-exon with `--all_path`).

### `MSA_output/expanded/`

- `CAN_expanded.fasta`: full expanded canonical alignment.
- `CAN_expanded_logo.png`: sequence logo for the expanded canonical alignment.
- `ALT_expanded.fasta` / `ALT_expanded_logo.png`: same for alternative.

### `MSA_output/expanded/MSA_path_query/raw/`

- `CAN_raw.fasta`: canonical MSA before HMM extension (raw sequences).
- `ALT_raw.fasta`: alternative MSA before HMM extension.

### `MSA_output/expanded/MSA_path_query/can/` (and `alt/`)

- `s_exon_donor_expanded.fasta`, `s_exon_acceptor_expanded.fasta`: extended MSAs for the flanking s-exons; always present.
- `s_exon_<id>_expanded.fasta`: extended MSA for each canonical path s-exon — with `--all_path` or `--all_path_and_filter`.
- `s_exon_<id>_raw.fasta`: same sequences before HMM filtering — **only with `--all_path_and_filter`**.

### `phylogeny/`

- `species_to_ott.csv`: species table with OTT/NCBI taxonomy mapping.
- `tree.nwk`: phylogenetic tree in **PastML-annotated Newick** format. Each node carries NHX attributes:
  ```
  Homo_sapiens:50[&&NHX:date=320.0:Presence=CAN]
  ```
  - `date`: estimated age of the node in million years (Ma).
  - `Presence`: inferred splicing state — `CAN`, `ALT`, or `BOTH`.
- `dating.txt`: summary of the estimated emergence date for the alternative event.
- `tree.svg` / `tree.png`: rendered annotated phylogenetic tree.

### `species_to_ott.csv` columns

- `Species`: normalized species name used in the tree workflow.
- `Presence`: event support state (`ALT`, `CAN`, or `BOTH`).
- `SequenceIDs_ALT`: ALT-side sequence IDs for this species (`NA` if none).
- `SequenceIDs_CAN`: CAN-side sequence IDs for this species (`NA` if none).
- `full_taxonomy`: source taxonomy string from sequence metadata.
- `OTT ID`: Open Tree Taxonomy identifier selected for the species.
- `taxo_otol`: lineage from OTT (`;`-separated ranks).
- `NCBI`: NCBI taxon ID associated with the selected OTT ID (if available).
