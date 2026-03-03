# Shire

Shire is the final packaged version of the PROMISE algorithm for
splicing-event analysis.

This repository currently packages the existing PROMISE workflow and scripts,
while progressively moving toward a cleaner event-centered output layout.

## Repository structure

- `pipeline/`: PROMISE legacy scripts and the Nextflow workflow (`Shire_main.nf`)
- `src/shire/`: Python CLI (`shire`) to run the workflow
- `docs/vignettes/`: long-form documentation and target output design

## Installation

```bash
cd Shire
python -m venv .venv
source .venv/bin/activate
pip install -U pip
pip install -e .
```

## System requirements

`requirements.txt` only covers Python packages.
External command-line tools are documented in:

- [SYSTEM_REQUIREMENTS.md](SYSTEM_REQUIREMENTS.md)
- [requirements.system.txt](requirements.system.txt)

## Quick start

```bash
shire run \
  --subset /path/to/subset_ENSG.txt \
  --table /path/to/EVENT_of_interest.csv \
  --mode c \
  --output-base /path/to/output
```

Mutually exclusive mode:

```bash
shire run --subset subset.txt --table events.csv --mode m
```

Show resolved workflow paths:

```bash
shire paths
```

## Run with Nextflow directly

```bash
nextflow run pipeline/Shire_main.nf \
  -c pipeline/nextflow_shire.config \
  --subset subset.txt \
  --table events.csv \
  --mode c
```

## Output organization

### Current output (legacy workflow)

By default, outputs are written under `./shire_results` with a gene-first,
legacy structure driven by current scripts.

Typical path pattern:

```text
shire_results/
  <GENE>/
    Shire/<EVENT>/
      msas_input/
      New_alignement/exclusif_paths/
      date_thoraxe/
      date_a3m/
```

### Target output (planned)

The target is an event-centered, self-contained layout (`event_<n>/` as the
main unit). This is documented in the vignette:

- [Output structure vignette (Markdown)](docs/vignettes/output_structure.md)
- [Output structure vignette (LaTeX)](docs/vignettes/output_structure.tex)

## Notes

- Default profile: local execution.
- SLURM profile is available with `-profile slurm`.
- You can resume Nextflow executions with `-resume`.
