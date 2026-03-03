# Shire

Version finale du repo package pour l'algo **PROMISE**.

## Contenu

- `pipeline/` : scripts historiques PROMISE + workflow Nextflow `Shire_main.nf`
- `src/shire/` : CLI Python (`shire`) pour lancer le workflow proprement

## Installation

```bash
cd Shire
python -m venv .venv
source .venv/bin/activate
pip install -U pip
pip install -e .
```

## Prérequis système

- `nextflow`
- Outils externes de bioinfo (`HMMER`, `MAFFT`, `HH-suite`, et optionnellement `ColabFold`)
- Entrées attendues par PROMISE (dossiers gènes/thoraxe, table événements)

Détail exact des binaires requis: voir [SYSTEM_REQUIREMENTS.md](SYSTEM_REQUIREMENTS.md).
Liste compacte des binaires: [requirements.system.txt](requirements.system.txt).

## Usage rapide

```bash
shire run \
  --subset /chemin/subset_ENSG.txt \
  --table /chemin/EVENT_of_interest.csv \
  --mode c \
  --output-base /chemin/output
```

Mode mutuellement exclusif:

```bash
shire run --subset subset.txt --table events.csv --mode m
```

Afficher les chemins résolus du pipeline:

```bash
shire paths
```

## Exécution Nextflow directe (sans CLI)

```bash
nextflow run pipeline/Shire_main.nf \
  -c pipeline/nextflow_shire.config \
  --subset subset.txt \
  --table events.csv \
  --mode c
```

## Notes

- Profil par défaut: exécution locale.
- Profil cluster SLURM disponible via `-profile slurm`.
- Les sorties sont écrites par défaut dans `./shire_results`.
