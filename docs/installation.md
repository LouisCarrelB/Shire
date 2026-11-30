# Installation

## Python

```bash
git clone https://github.com/LouisCarrelB/Shire.git
cd Shire
pip install -e .
```

Install from a clone, and keep it editable: the Nextflow workflow and the
scripts it calls live in `pipeline/` inside the repository, and the `shire`
command looks for them next to its own package. `pip install` from a URL gives
you the command without the pipeline, and you then have to pass
`--pipeline-dir`.

That installs the `shire` command and the Python dependencies listed in
`pyproject.toml`: biopython, numpy, pandas, scipy, matplotlib, logomaker,
ete3, editdistance, requests, tqdm. Python 3.10 or later.

`ete3` draws trees through Qt, which needs `PyQt5`. Shire does not install it:
the only thing that uses it is the full circular tree rendering, which is off
by default, and the dating step imports the Qt classes defensively so that
their absence costs nothing. If you do want that rendering, `pip install PyQt5`
and pass `--render-full-tree` to `date_by_two_msa.py`; on a headless machine add
`export QT_QPA_PLATFORM=offscreen`.

## Command line tools

These are not pip-installable and the pipeline calls them directly:

| Tool | Used for |
|---|---|
| `nextflow` | running the workflow (23.04 or later) |
| `mafft` | aligning the seeds and the extracted regions |
| `hmmbuild`, `hmmsearch`, `hmmalign`, `hmmemit`, `hmmstat` | HMMER 3, profiles of the event region |
| `hhmake` | HH-suite, profile of a seed alignment |
| `pastml` | only for `--reconstruction-method pastml` |

```bash
conda install -c conda-forge -c bioconda nextflow mafft hmmer hhsuite
pip install pastml          # only if you want --reconstruction-method pastml
```

Check them with:

```bash
for cmd in nextflow mafft hmmbuild hmmsearch hmmalign hmmemit hmmstat hhmake; do
  command -v "$cmd" >/dev/null || echo "missing: $cmd"
done
```

`colabfold_search` is not required. It is one way of producing the input
alignments, and `tools/colabfold_msa.sh` wraps the call we used, but the
alignments can come from anywhere.

## On a cluster

`--profile slurm` switches the executor and applies the memory and time figures
of `pipeline/nextflow_shire.config`. Those figures are deliberately generous:
the alignment steps hold whole A3M files in memory and an alignment of twenty
thousand sequences over a long protein is not small. Adjust them in the profile
rather than in the processes.

Keep one cpu per task. MAFFT is called without a thread setting, its
multi-threaded path is not deterministic, and on more than one core a run
occasionally ends with an empty `exclusif_paths` folder.

Two practical points from running this on a shared cluster:

- Nextflow unpacks itself under `$NXF_HOME` and writes to `$TMPDIR`. On nodes
  where `/tmp` is a small tmpfs this fails in ways that look unrelated
  (`Unable to initialize nextflow environment`). Point both at a path with room.
- one gene per Nextflow run. `--output-base` is the gene folder, and every step
  checks it. A SLURM array over a list of gene IDs is the way to process many.
