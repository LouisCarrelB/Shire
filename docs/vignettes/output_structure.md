# Shire Output Structure Vignette

This vignette defines the target event-centered output structure for Shire.

Status: **planned target layout**. The current pipeline may still emit legacy
paths while migration is ongoing.

## Target layout

```text
Shire/
  event_<n>/
    MSA_input/
      <gene_id>/
        <transcript_id>/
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
        HMM/
          CAN_seed.hmm
          ALT_seed.hmm (none if skipped exon event)
      expanded/
        CAN_expanded.fasta
        CAN_expanded_logo.png
        ALT_expanded.fasta
        ALT_expanded_logo.png
        MSA_path_query_/
          <gene_id>/
            <transcript_id>/
              s_exon_1_expanded.fasta
              s_exon_2_expanded.fasta
              s_exon_3_expanded.fasta
              ...
    phylogeny/
      species_list.csv
      tree.nwk
      dating.txt
      tree.svg
      info.txt
  event_<n+1>/
    ... same structure ...
```

## Design rationale

- One event folder is one independent analysis unit.
- Inputs and outputs are grouped in predictable subfolders.
- Easier reproducibility, debugging, and downstream parsing.
- Cleaner handoff between alignment, profiling, and phylogeny steps.
