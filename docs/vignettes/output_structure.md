# Shire Output Structure Vignette


## Target layout

```text
Shire/
  event_<n>/
    MSA_input/
      can_(or_alt)/
          msa_annotated.a3m
          profile_a3m_to_query.png
          profile_a3m_to_event.png
          info.txt
    MSA_output/
      seed/
        CAN_seed.fasta
        CAN_seed_logo.png
        ALT_seed.fasta
        ALT_seed_logo.png
        CAN_ALT_aligned_logo.png (if MEX event)
        HMM/
          CAN_seed.hmm
          ALT_seed.hmm (none if skipped exon event)
      expanded/
        CAN_expanded.fasta
        CAN_expanded_logo.png
        ALT_expanded.fasta
        ALT_expanded_logo.png
        CAN_ALT_aligned_logo.png (if MEX event)
        MSA_path_query_/
          can_(or_alt)/
              donor.fasta
              acceptor.fasta
              s_exon_1_expanded.fasta
              s_exon_2_expanded.fasta
              s_exon_3_expanded.fasta
              ...
    phylogeny/
      species_to_ott.csv
      tree.nwk
      dating.txt
      tree.svg
      tree.png
      info.txt
  event_<n+1>/
    ... same structure ...
```

## What each file is for

### `MSA_input/<gene_id>/<transcript_id>/`

- `msa_annotated.a3m`: input alignment used for the event, with annotations after alignement with the event of interest.
- `profile_a3m_to_query.png`: profile/coverage view of the alignment against the query.
- `profile_a3m_to_event.png`: profile/coverage view focused on the event region.
- `info.txt`: metadata for this input alignment (gene, transcript, run notes).

### `MSA_output/seed/`

- `CAN_seed.fasta`: canonical seed alignment (FASTA).
- `CAN_seed_logo.png`: sequence logo for canonical seed alignment.
- `ALT_seed.fasta`: alternative seed alignment (FASTA).
- `ALT_seed_logo.png`: sequence logo for alternative seed alignment.

#### `MSA_output/seed/HMM/`

- `CAN_seed.hmm`: HMM profile built from canonical seed sequences.
- `ALT_seed.hmm`: HMM profile built from alternative seed sequences (absent for skipped-exon cases).

### `MSA_output/expanded/`

- `CAN_expanded.fasta`: canonical expanded alignment after extension.
- `CAN_expanded_logo.png`: sequence logo for canonical expanded alignment.
- `ALT_expanded.fasta`: alternative expanded alignment after extension.
- `ALT_expanded_logo.png`: sequence logo for alternative expanded alignment.

#### `MSA_output/expanded/MSA_path_query_/<gene_id>/<transcript_id>/`

- `s_exon_1_expanded.fasta`, `s_exon_2_expanded.fasta`, ...:
  expanded alignments for each s-exon segment used to build the event profile.

### `phylogeny/`

- `species_lits.csv`: species table enriched with OTT/NCBI mapping.
- `tree.nwk`: phylogenetic tree in Newick format.
- `dating.txt`: dating output for the event.
- `tree.svg`: rendered tree figure.
- `info.txt`: metadata and run notes for the phylogeny block.

#### `species_list.csv` columns

This file is written by the dating module (`date_by_two_msa.py`) and is used to
build the phylogeny and estimate event timing.

Practical note: despite the `.csv` extension, this table is tab-separated
(`sep="\\t"` in the current implementation).

- `Species`: normalized species name used in the tree workflow.
- `Presence`: event support state in this species (`ALT`, `CAN`, or `BOTH`).
- `SequenceIDs_ALT`: ALT-side sequences IDs found for this species (`NA` if none).
- `SequenceIDs_CAN`: CAN-side sequences IDs found for this species (`NA` if none).
- `full_taxonomy`: source taxonomy string from sequence metadata (used for OTT disambiguation).
- `OTT ID`: Open Tree Taxonomy identifier selected for the species.
- `taxo_otol`: lineage reconstructed from OTT (stored as `;`-separated ranks).
- `NCBI`: NCBI taxon ID associated with the selected OTT ID (if available).
