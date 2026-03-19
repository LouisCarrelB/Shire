# System Requirements

`requirements.txt` and `pyproject.toml` only install Python packages.
The PROMISE/Shire pipeline also relies on external command-line tools.

## Required Binaries

- `nextflow`
- `mafft`
- HMMER 3 tools:
  - `hmmbuild`
  - `hmmsearch`
  - `hmmalign`
  - `hmmemit`
  - `hmmstat`
- HH-suite tools:
  - `hhmake`
  - `hhalign`

## Optional / Mode-specific

- `colabfold_search` (required when running the ColabFold step to generate A3M from query FASTA)
  - used by `pipeline/CF_MSAgeneration.sh`

## Install Example (Conda)

```bash
conda install -c conda-forge -c bioconda \
  nextflow hmmer mafft hhsuite colabfold
```

## Quick Check

```bash
for cmd in nextflow mafft hmmbuild hmmsearch hmmalign hmmemit hmmstat hhmake hhalign; do
  command -v "$cmd" >/dev/null || echo "missing: $cmd"
done
```

When `msa_input_path` is not provided (CF-generated A3M mode):

```bash
command -v colabfold_search >/dev/null || echo "missing: colabfold_search"
```

## Notes

- `pipeline/CF_MSAgeneration.sh` currently contains `module load colabfold/...` for cluster environments.
- On local machines without environment modules, adapt this script (or preload your environment) before running.
