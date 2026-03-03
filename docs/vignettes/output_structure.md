# Shire Output Structure Vignette

This vignette describes the target event-centered output layout for Shire.

Status: target design (planned). The current pipeline still writes legacy
outputs while migration is in progress.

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

## Rationale

- One folder per event.
- Self-contained event outputs.
- Easier reproducibility, debugging, and downstream analysis.
- Clear split between MSA input, MSA output, and phylogeny artifacts.

## Alternate formats

- HTML: `docs/vignettes/output_structure.html`
- LaTeX: `docs/vignettes/output_structure.tex`
