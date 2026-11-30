#!/bin/bash
# Build one MSA for one query sequence with colabfold_search.
#
# This is the search we used for the published runs. It is not part of the
# pipeline: Shire takes the resulting alignment as input. Any other homologue
# search works as long as the first sequence of the alignment is the query.
#
#   colabfold_msa.sh <query.fasta> <output_dir> [threads]
#
# Needs colabfold_search on PATH and COLABFOLD_DB pointing at the ColabFold
# databases (uniref30 + colabfold_envdb). On a machine with environment
# modules, load colabfold before calling this script.
#
# Writes <output_dir>/0.a3m, which is what you pass to
#   shire run --msa can=<output_dir>/0.a3m
set -euo pipefail

query_fasta="${1:-}"
output_dir="${2:-}"
threads="${3:-${SLURM_CPUS_PER_TASK:-4}}"

if [ -z "$query_fasta" ] || [ -z "$output_dir" ]; then
  echo "usage: $0 <query.fasta> <output_dir> [threads]" >&2
  exit 2
fi
if [ ! -f "$query_fasta" ]; then
  echo "query FASTA not found: $query_fasta" >&2
  exit 1
fi
if ! command -v colabfold_search >/dev/null; then
  echo "colabfold_search not found on PATH" >&2
  exit 1
fi
if [ -z "${COLABFOLD_DB:-}" ]; then
  echo "COLABFOLD_DB is not set (directory holding the ColabFold databases)" >&2
  exit 1
fi

mkdir -p "$output_dir"
colabfold_search --threads="$threads" --db-load-mode=2 \
  "$query_fasta" "$COLABFOLD_DB" "$output_dir"

if [ ! -f "$output_dir/0.a3m" ]; then
  echo "colabfold_search finished but $output_dir/0.a3m is missing" >&2
  exit 1
fi
echo "$output_dir/0.a3m"
