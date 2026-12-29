#!/usr/bin/env python3
import argparse
import csv
import json
import os
import re
import sqlite3
import subprocess
import sys
from io import StringIO
from collections import Counter, defaultdict
import time
import requests
import tqdm
import pandas as pd
import numpy as np
from typing import List
import matplotlib.pyplot as plt

from Bio import AlignIO, Entrez, Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import PairwiseAligner, substitution_matrices

from ete3 import Tree
# Le rendu circulaire complet (--render-full-tree) passe par ete3.treeview, qui
# exige PyQt5. Ce rendu est OFF par defaut : on n'impose donc pas PyQt5 a
# l'installation, et on le signale clairement si quelqu'un le demande sans
# l'avoir. Sans ce garde-fou, l'import plante au chargement du module et c'est
# toute la datation qui tombe.
try:
    from ete3 import TreeStyle, NodeStyle, TextFace, RectFace
    _ETE3_TREEVIEW = True
except ImportError:  # pragma: no cover
    TreeStyle = NodeStyle = TextFace = RectFace = None
    _ETE3_TREEVIEW = False



from event_status import catch_crashes, write_failure
from ncbi_taxonomy import FILES as NCBI_FILES, NcbiTaxonomy
from requests.adapters import HTTPAdapter
from requests.exceptions import ReadTimeout, ConnectionError, HTTPError
from urllib3.util.retry import Retry

os.environ['QT_QPA_PLATFORM'] = 'offscreen'


def load_local_ott_data(taxonomy_tsv_path: str,
                        synonyms_tsv_path: str):
    """
    Charge taxonomy.tsv et synonyms.tsv au format OpenTree, et renvoie :
      - name_to_ott    : dict { nom.lower()    → liste d’OTT ID (strings) }
      - synonym_to_ott : dict { synonyme.lower() → liste d’OTT ID (strings) }
      - ott_to_parent  : dict { OTT ID (string) → parent OTT ID (string ou "") }
      - ott_to_name    : dict { OTT ID (string) → nom canonique (string) }
    """
    taxonomy_df = pd.read_csv(
        taxonomy_tsv_path,
        sep=r"\t\|\t",
        engine="python",
        quoting=csv.QUOTE_NONE,
        dtype=str,
        header=0
    )
    taxonomy_df.columns = taxonomy_df.columns.str.strip().str.lower()

    synonyms_df = pd.read_csv(
        synonyms_tsv_path,
        sep=r"\t\|\t",
        engine="python",
        quoting=csv.QUOTE_NONE,
        dtype=str,
        header=0
    )
    synonyms_df.columns = synonyms_df.columns.str.strip().str.lower()

    # On peut avoir plusieurs OTT ID pour un même nom, donc on regroupe en liste
    name_to_ott = {}
    for name, uid in zip(taxonomy_df['name'].str.lower(), taxonomy_df['uid']):
        name_to_ott.setdefault(name, []).append(uid)

    synonym_to_ott = {}
    for name, uid in zip(synonyms_df['name'].str.lower(), synonyms_df['uid']):
        synonym_to_ott.setdefault(name, []).append(uid)

    ott_to_parent = dict(zip(taxonomy_df['uid'], taxonomy_df['parent_uid']))
    ott_to_name   = dict(zip(taxonomy_df['uid'], taxonomy_df['name']))

    return name_to_ott, synonym_to_ott, ott_to_parent, ott_to_name


def get_lineage(ott_id: str,
                ott_to_parent: dict,
                ott_to_name: dict) -> list:
    """
    Remonte la lignée d'un OTT ID jusqu'à la racine (kingdom),
    et renvoie une liste de noms (du plus spécifique au plus général).
    """
    lineage = []
    visited = set()
    current = ott_id

    while current and current not in visited:
        visited.add(current)
        name = ott_to_name.get(current)
        if name:
            lineage.append(name)
        parent = ott_to_parent.get(current, "")
        if not parent or parent == current:
            break
        current = parent

    return lineage






session = requests.Session()
retries = Retry(
    total=5,
    backoff_factor=0.5,
    status_forcelist=[429, 500, 502, 503, 504],
    allowed_methods=["GET"]
)
adapter = HTTPAdapter(max_retries=retries)
session.mount("https://", adapter)
session.mount("http://", adapter)


# --- Résolution accession -> espèce : LOCAL (défaut) ou API (option) ---
# Mode :
#   UNIREF_TAX_MODE=local  (défaut) -> lookup sqlite des headers UniRef/envdb de
#                                       ColabFold (Tax=<species>). Instantané, zéro réseau.
#   UNIREF_TAX_MODE=api             -> force les requêtes UniProt/EBI (ancien comportement).
# La base sqlite est construite par build_uniref_species_db.py.
_TAX_MODE = os.environ.get("UNIREF_TAX_MODE", "local").strip().lower()
# Chemin de la base sqlite accession -> espece. Pas de defaut : sans elle, la
# resolution passe par le reseau (UniProt/EBI), ce qui marche mais est lent.
_SPECIES_DB_PATH = os.environ.get("UNIREF_SPECIES_DB", "")
# En mode local, si une accession manque dans le sqlite : fallback réseau ? OFF par défaut.
_UNIREF_NET_FALLBACK = os.environ.get("UNIREF_TAX_NET_FALLBACK", "0") == "1"
_species_conn = None  # None = pas encore tenté ; False = indisponible

# Nœuds de regroupement NCBI / metagénomiques qui ne sont PAS des espèces : à
# exclure de la datation (sinon placés à la racine de l'arbre = LUCA artefactuel).
_NONSPECIES_TAXA = {
    "cellular organisms",
    "environmental samples",
    "unclassified sequences",
    "prokaryotic environmental samples",
}


def _species_db():
    """Connexion sqlite read-only (singleton paresseux). Renvoie None si absente."""
    global _species_conn
    if _species_conn is None:
        if not _SPECIES_DB_PATH:
            print("[INFO] UNIREF_SPECIES_DB non defini — resolution accession -> espece "
                  "par le reseau (UniProt/EBI). Voir tools/build_uniref_species_db.py "
                  "pour construire la base locale.")
            _species_conn = False
            return None
        try:
            if os.path.isfile(_SPECIES_DB_PATH):
                _species_conn = sqlite3.connect(
                    f"file:{_SPECIES_DB_PATH}?mode=ro", uri=True, check_same_thread=False
                )
            else:
                print(f"[WARN] UNIREF_SPECIES_DB introuvable ({_SPECIES_DB_PATH}) "
                      f"— get_organism_info retombe sur le réseau (UniProt/EBI).")
                _species_conn = False
        except Exception as e:
            print(f"[WARN] Ouverture {_SPECIES_DB_PATH} échouée: {e}")
            _species_conn = False
    return _species_conn or None


def _species_from_local(accession):
    """accession (sans préfixe UniRef100_) -> (nom d'espèce, taxid NCBI), ou None si absent."""
    conn = _species_db()
    if conn is None:
        return None
    try:
        row = conn.execute(
            "SELECT species, taxid FROM tax WHERE ac=? LIMIT 1", (accession,)
        ).fetchone()
        sp = row[0] if row and row[0] else None
        # Nœuds de regroupement NCBI (PAS des espèces) : taxonomie non résolue tombée
        # sur un rang haut / metagénomique. Les traiter comme des espèces les place à
        # la racine de l'arbre (life/LUCA artefactuel) ou avec une lignée dégénérée
        # ("cellular;life", "prokaryotic;life"). On les renvoie comme un miss ->
        # "Unknown" -> exclues du placement.
        #   "cellular organisms" (taxid 131567, ~51 776 accs), "environmental samples"
        #   (~11 121), "unclassified sequences" (~3 530), "prokaryotic environmental
        #   samples". Les "X environmental sample" avec un vrai taxon X (lignée
        #   complète) sont conservés.
        if not sp or sp.strip().lower() in _NONSPECIES_TAXA:
            return None
        return sp, str(row[1] or "")
    except Exception:
        return None

def get_organism_info(uniprot_id_or_list, timeout=5):
    """
    Récupère le nom scientifique et le taxid NCBI d’un UniProtKB AC (A…), ou d’une
    entrée UniParc (UPI…). Accepte un ID unique ou une liste d'IDs, et renvoie un
    couple (nom, taxid) ou une liste de couples.
    Retourne ('Unknown', '') si échec ou timeout.
    """
    # Mode batch: liste/tuple d'IDs -> liste de résultats alignée
    if isinstance(uniprot_id_or_list, (list, tuple)):
        results = []
        for uid in uniprot_id_or_list:
            results.append(get_organism_info(uid, timeout=timeout))
        return results

    uniprot_id = uniprot_id_or_list

    # 0) Mode LOCAL (défaut) : lookup sqlite UniRef/envdb — instantané, zéro réseau.
    #    - base présente + hit  -> espèce
    #    - base présente + miss -> "Unknown" (sauf fallback réseau explicite)
    #    - base ABSENTE         -> on retombe sur le réseau (zéro régression)
    #    Mode API (UNIREF_TAX_MODE=api) : on saute ce bloc -> requêtes UniProt/EBI.
    if _TAX_MODE != "api" and _species_db() is not None:
        local = _species_from_local(uniprot_id)
        if local:
            return local
        if not _UNIREF_NET_FALLBACK:
            return "Unknown", ""

    try:
        # 1) UniParc
        if uniprot_id.startswith("UPI"):
            url = f"https://rest.uniprot.org/uniparc/{uniprot_id}.json"
            r = session.get(url, timeout=timeout)
            r.raise_for_status()
            parc = r.json()
            xrefs = parc.get("uniParcCrossReferences", [])
            if xrefs:
                organism = xrefs[0].get("organism") or {}
                if organism.get("scientificName"):
                    return organism["scientificName"], str(organism.get("taxonId") or "")

        # 2) UniProtKB
        else:
            url = f"https://www.ebi.ac.uk/proteins/api/proteins/{uniprot_id}"
            r = session.get(url, timeout=timeout)
            r.raise_for_status()
            prot = r.json().get("organism", {})
            return get_organism_name(prot), str(prot.get("taxonomy") or "")

    except (ReadTimeout, ConnectionError):
        # timeout ou perte de connexion, on retente via le Retry configuré
        return "Unknown", ""
    except HTTPError:
        # 404, 5xx non résolus par le retry
        return "Unknown", ""
    except Exception:
        return "Unknown", ""

    return "Unknown", ""


def get_organism_name(organism_info):
    names = organism_info.get("names", [])
    for name_entry in names:
        if name_entry.get("type", "") == "scientific":
            return name_entry.get("value", "")
    return "Unknown"




def extract_id(sequence_id, full=False):
    """
    Extrait l'identifiant de la séquence selon les règles suivantes :
      - Si le premier token (avant espace) commence par "ENS" ou "Wb", retourne ce token.
      - Sinon, si le deuxième token contient des ":" (indiquant une taxonomie),
        retourne un tuple composé du premier token (l'ID de la séquence)
        et du genre (le premier élément du deuxième token, séparé par ":").
      - Sinon, tente d'extraire l'identifiant via une expression régulière (après le dernier underscore).
    
    Exemples :
      >SRX9008526 Forsterygion:Tripterygiidae:Blenniiformes:Actinopteri:Chordata pA:0.000, pB: 1.000
      retournera : ("SRX9008526", "Forsterygion")
    
    Args:
      sequence_id (str): La chaîne d'identification ou l'en-tête complet de la séquence.
    
    Returns:
      Union[str, tuple]: Soit un string (pour les cas "ENS" ou "Wb"), soit un tuple (ID, genre).
    """
    tokens = sequence_id.split()
    if tokens[0].startswith("ENS") or tokens[0].startswith("Wb"):
        return tokens[0], None, None
    elif len(tokens) > 1 and ":" in tokens[1] and not tokens[1].startswith(("pA:", "score:")):
        # Séparer le deuxième token par ":"
        parts = tokens[1].split(":")
        genre = parts[0] if len(parts) >= 1 else None
        # Optionnel : récupérer la famille et l'ordre s'ils existent
        family = parts[1] if len(parts) >= 2 else None
        order = parts[2] if len(parts) >= 3 else None
        # Si on demande le mode "full", retourner la chaîne entière
        if full:
            return tokens[0], tokens[1], None
        else:
            return tokens[0], genre, tokens[1]
    else:
        seq = tokens[0]
        # Si UniRef100_xxx, ne garder que xxx
        if seq.startswith("UniRef100_"):
            seq = seq.split("_", 1)[1]
        # Si ça commence par '>', le retirer
        seq = seq.lstrip(">")
        return seq, None, None
    

def get_and_save_cleaned_newick(valid_ott_ids, newick_file):
    if not valid_ott_ids:
        print("No valid OTT IDs provided.")
        return None

    url = "https://api.opentreeoflife.org/v3/tree_of_life/induced_subtree"
    headers = {"Content-Type": "application/json"}
    data = {
        "ott_ids": valid_ott_ids,
        "format": "newick",
        "label_format": "name"
    }

    try:
        response = requests.post(url, json=data, headers=headers)
        if response.status_code == 200:
            raw_tree_data = response.json()
            if 'newick' in raw_tree_data:
                newick_tree = raw_tree_data['newick'].replace("''", "")
                with open(newick_file, "w", encoding="utf-8") as f:
                    f.write(newick_tree)
                print(f"[OK] Cleaned Newick tree saved in '{newick_file}'")
                return newick_tree
            else:
                print("[ERREUR] No Newick data in response.")
                return None
        else:
            json_response = response.json()
            unknown_ott_ids = json_response.get("unknown", {})
            invalid_ott_ids = [int(k.replace("ott", "")) for k in unknown_ott_ids.keys()]
            print(f"[INFO] Invalid OTT IDs detected: {invalid_ott_ids}")

            filtered_ids = [i for i in valid_ott_ids if i not in invalid_ott_ids]
            if filtered_ids:
                print("[INFO] Retrying with filtered OTT IDs...")
                return get_and_save_cleaned_newick(filtered_ids, newick_file)
            else:
                print("[ERREUR] All OTT IDs are invalid after filtering.")
                return None

    except Exception as e:
        print("[ERREUR] Exception occurred while retrieving tree:", e)
        return None
    


def format_taxon_for_newick(name: str) -> str:
    """
    Nettoie et formate un nom de taxon pour l'insertion dans un arbre Newick.
    Conserve 'life' tel quel pour garder la racine détectable.
    """
    if name.strip().lower() == "life":
        return "life"

    name = name.strip()
    name = name.replace("(", "").replace(")", "")
    name = name.replace("'", "").replace('"', "")
    name = name.replace(";", "")     # underscores → espace
    name = re.sub(r"\s+", " ", name)       # espaces multiples → un seul

    parts = name.split()
    if not parts:
        return "UnknownTaxon"
    parts = [parts[0].capitalize()] + [p.lower() for p in parts[1:]]

    return " ".join(parts)



def escape_taxon(taxon: str) -> str:
    """
    Protège les noms de taxons contenant des caractères spéciaux pour le format Newick.
    """
    return f"'{taxon}'" if re.search(r"[():;,]", taxon) else taxon




def dict_to_newick(node_dict: dict, depth=0, _seen: set = None) -> str:
    if _seen is None:
        _seen = set()
    parts = []
    for taxon, subtree in sorted(node_dict.items()):
        if subtree:
            child_str = dict_to_newick(subtree, depth + 1, _seen)
            # Nœud interne : rendre anonyme si le nom est déjà utilisé ailleurs
            # (évite "Ambiguous node name" dans ETE3 causé par des lignées OTT incohérentes)
            label = escape_taxon(taxon) if taxon not in _seen else ""
            _seen.add(taxon)
            parts.append(f"({child_str}){label}")
        else:
            parts.append(escape_taxon(taxon))
    return ",".join(parts)


def build_newick_from_taxo(csv_path: str, newick_file: str) -> str:
    """
    Construit un arbre Newick à partir d’un CSV contenant :
    - Species Name
    - OTT ID
    - taxo_otol : hiérarchie taxonomique (du plus spécifique au plus général)
    - NCBI
    """
    tree = {}

    with open(csv_path, newline="", encoding="utf-8") as cf:
        reader = csv.DictReader(cf, delimiter="\t")
        for row in reader:
            raw_lineage = row.get("taxo_otol", "").split(";")
            cleaned_lineage = []

            for t in raw_lineage:
                t_clean = format_taxon_for_newick(t)
                if t_clean:
                    cleaned_lineage.append(t_clean)

            if not cleaned_lineage or "Life" not in [t.capitalize() for t in cleaned_lineage]:
                continue

            # Remplace la feuille terminale par le nom d'espèce formaté (plus propre)
            species_name = row.get("Species", "").strip()
            if species_name:
                cleaned_lineage[0] = format_taxon_for_newick(species_name)

            lineage = list(reversed(cleaned_lineage))

            # Force every lineage through "Cellular organisms", placed right below
            # "life": normalise any existing variant to one canonical node, then
            # insert it right after "life" when the lineage doesn't already contain it.
            CELL = "cellular_organisms"
            lineage = [CELL if t.lower().replace("_", " ").strip() == "cellular organisms"
                       else t for t in lineage]
            if CELL not in lineage:
                life_i = next((i for i, t in enumerate(lineage) if t.lower() == "life"), 0)
                lineage.insert(life_i + 1, CELL)

            current = tree
            for taxon in lineage:
                if taxon not in current:
                    current[taxon] = {}
                current = current[taxon]


    # Racine = "life" si présente, sinon racine générique
    root_key = next((k for k in tree if k.lower() == "life"), None)
    if root_key:
        newick_body = dict_to_newick(tree[root_key])
        newick_str = f"({newick_body})'{root_key}';"
    else:
        newick_body = dict_to_newick(tree)
        newick_str = f"({newick_body})'ROOT';"

    with open(newick_file, "w", encoding="utf-8") as outf:
        outf.write(newick_str)

    return newick_str




def create_species_gene_dict(csv_file):
    species_gene_dict = {}
    with open(csv_file, mode='r', encoding='utf-8') as file:
        reader = csv.DictReader(file)
        for row in reader:
            species = row.get('Species')
            gene_id = row.get('GeneID')
            if species and gene_id:
                if species in species_gene_dict:
                    species_gene_dict[species].add(gene_id)
                else:
                    species_gene_dict[species] = {gene_id}
    species_gene_dict = {species: list(gene_ids) for species, gene_ids in species_gene_dict.items()}
    return species_gene_dict



def format_species_name(name):
    """
    Transforme un nom de taxon complexe en 'Genre_espece'.
    Exemples :
      'homo_sapiens'                       → 'Homo_sapiens'
      'homo sapiens'                       → 'Homo_sapiens'
      'Salpingoeca_rosetta_(strain_xyz)'   → 'Salpingoeca_rosetta'
      'Genus species extra info'           → 'Genus_species'
    """
    # 1) Enlever toute parenthèse et son contenu
    name = re.sub(r"\s*\([^)]*\)", "", name)

    # 2) Découper sur espace ou underscore
    parts = re.split(r"[ _]+", name.strip())

    # 3) Ne garder que les deux premiers éléments (genre + espèce)
    if len(parts) >= 2:
        genus, species = parts[0], parts[1]
    elif parts:
        genus, species = parts[0], ""
    else:
        return ""

    # 4) Formater et rejoindre
    genus_fmt   = genus.capitalize()
    species_fmt = species.lower()
    return f"{genus_fmt}_{species_fmt}" if species_fmt else genus_fmt


_NCBI = None


def _ncbi_taxonomy(timetree_dir):
    """Taxonomie NCBI, chargee une fois. Elle remplace la lignee absente des MSA ColabFold."""
    global _NCBI
    if _NCBI is None:
        folder = os.path.join(timetree_dir or "", "ncbi_taxonomy")
        missing = [f for f in NCBI_FILES if not os.path.isfile(os.path.join(folder, f))]
        if missing or not timetree_dir:
            # Sans lignee, un nom porte par deux organismes se choisit au hasard :
            # l'arbre est faux sans que rien n'echoue. On s'arrete.
            raise FileNotFoundError(
                f"the species of a ColabFold MSA are resolved with the NCBI taxonomy: "
                f"{', '.join(missing)} expected in <timetree_dir>/ncbi_taxonomy "
                f"(timetree_dir: {timetree_dir or 'not given'}). See docs/reference-data.md")
        _NCBI = NcbiTaxonomy(folder)
    return _NCBI


# Procaryotes sans nom (`gamma proteobacterium`) et symbiotes, qui portent le nom de
# leur hote (`Solemya velum gill symbiont`). Teste sur le nom complet, ici seulement :
# dans l'arbre, `[Eubacterium] siraeum` s'ecrit `_eubacterium__siraeum`.
_UNNAMED_RE = re.compile(r"_\w*(?:bacterium|archaeon|symbionts?)(?=$|[^A-Za-z])", re.IGNORECASE)


def _pool_label(name, taxid, ncbi):
    """Etiquette d'une sequence du pool, ou None si son taxon n'est pas un organisme.

    UniRef nomme une sequence partagee par plusieurs especes d'apres leur ancetre
    commun (Bilateria, Bovinae), et beaucoup d'entrees viennent de metagenomes ou de
    symbiotes. L'etiquette ne garde que deux mots, qui suffisent a les deguiser en
    especes : `marine sediment metagenome` devient Marine_sediment. Le test porte
    donc sur le nom complet et sur le rang du taxid.

    Un virus garde son nom complet, dont les deux premiers mots sont souvent ceux de
    l'hote (Bodo saltans virus). Il est liste, jamais place dans l'arbre.
    """
    if not name or name == "Unknown":
        return None
    lineage = ncbi.names(taxid)
    full = (lineage[0] if lineage else name).replace(" ", "_")
    if "Viruses" in lineage or _is_viral_taxon(full):
        return full[:1].upper() + full[1:]
    label = format_species_name(name)
    if any(_is_undatable_taxon(n) or _UNNAMED_RE.search(n) for n in (label, full)):
        return None
    if lineage and not ncbi.is_genus_or_below(taxid, name):
        return None
    return label


def create_gene_organism_table(msa_file, csv_file, output_file, timetree_dir=None):
    """
    Charge un MSA FASTA, récupère pour chaque enregistrement :
    - GeneID (seq_id)
    - Organism (nom formaté)
    - full_taxonomy (depuis extract_id ou 'Unknown')
    - bit/res, miss_inser, e_value (si présents dans la description)
    - NCBI_taxid (séquences du pool sans lignée dans l'en-tête)
    Sauvegarde un TSV avec colonnes GeneID, Organism, full_taxonomy, bit/res, miss_inser, e_value, NCBI_taxid.
    Retourne l'ensemble des organismes uniques formatés.
    """

    # Charger le dictionnaire Species-GeneID
    species_gene_dict = create_species_gene_dict(csv_file)

    results = []
    species_set = set()
    if not os.path.isfile(msa_file) or os.path.getsize(msa_file) == 0:
        print(f"[INFO] No sequences in {msa_file} (0 records) — treating as empty set.")
        return species_set
    alignments = AlignIO.read(msa_file, "fasta")
    seq_ids_Uniprot = set()

    pending_ids = []
    records_cache = []

    for record in tqdm.tqdm(alignments):
        seq_id, organism_name, all_taxonomy = extract_id(record.description)
        tax_field = all_taxonomy if all_taxonomy else "Unknown"

        # Résolution de l’organisme via table locale
        if not organism_name:
            for species, gene_ids in species_gene_dict.items():
                if seq_id in gene_ids:
                    organism_name = species
                    break

        # Sinon, on batchera l'appel API après la boucle
        if not organism_name:
            seq_ids_Uniprot.add(seq_id)
            pending_ids.append(seq_id)

        records_cache.append({
            "seq_id": seq_id,
            "organism_name": organism_name,
            "tax_field": tax_field,
            "desc": record.description
        })

    # Résolution batch des IDs UniProt/UniParc (par blocs de 200)
    org_map = {}
    left_out = {}
    if pending_ids:
        ncbi = _ncbi_taxonomy(timetree_dir)
        unique_ids = list(dict.fromkeys(pending_ids))
        chunk_size = 200
        for i in range(0, len(unique_ids), chunk_size):
            chunk = unique_ids[i:i + chunk_size]
            chunk_res = get_organism_info(chunk) or []
            for uid, (name, taxid) in zip(chunk, chunk_res):
                label = _pool_label(name, taxid, ncbi)
                if label:
                    org_map[uid] = label, taxid
                elif name and name != "Unknown":
                    left_out[uid] = name
    if left_out:
        examples = sorted(set(left_out.values()))
        print(f"[INFO] {len(left_out)} sequences left out, their taxon is not an organism "
              f"({', '.join(examples[:6])}{', ...' if len(examples) > 6 else ''})")

    # Construction finale (même output qu'avant)
    for item in records_cache:
        seq_id = item["seq_id"]
        organism_name = item["organism_name"]
        if organism_name:
            formatted_name, taxid = format_species_name(organism_name), ""
        else:
            formatted_name, taxid = org_map.get(seq_id, ("", ""))

        if formatted_name and organism_name != "Unknown":
            # Extraction des métriques depuis la description
            desc = item["desc"]
            bitres = re.search(r"bit/res=([\d\.]+)", desc)
            miss = re.search(r"miss_inser=(\d+)", desc)
            e_val = re.search(r"[Ee][- ]?value=([\deE\.-]+)", desc)

            results.append({
                "GeneID": seq_id,
                "Organism": formatted_name,
                "full_taxonomy": item["tax_field"],
                "bit/res": bitres.group(1) if bitres else "NA",
                "miss_inser": miss.group(1) if miss else "NA",
                "e_value": e_val.group(1) if e_val else "NA",
                "NCBI_taxid": taxid
            })
            species_set.add(formatted_name)

    with open(output_file, mode="w", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=["GeneID", "Organism", "full_taxonomy", "bit/res", "miss_inser", "e_value", "NCBI_taxid"],
            delimiter='\t'
        )
        writer.writeheader()
        writer.writerows(results)

    return species_set

def _infer_macroclade(tax: str) -> str:
    """Déduit un macro-clade (grossier) depuis 'A:B;C:D' pour éviter les mélanges."""
    toks = set(t.strip().lower() for t in re.split(r'[:;]', tax or '') if t.strip())
    if 'aves' in toks: return 'Aves'
    if any(k in toks for k in ['animalia','metazoa','chordata','vertebrata','mammalia','actinopteri','arthropoda','tetrapoda','sarcopterygii','euteleostomi']):
        return 'Animalia'
    if any(k in toks for k in ['plantae','streptophyta','embryophyta','tracheophyta','magnoliopsida','eudicotyledons','spermatophyta']):
        return 'Plantae'
    if any(k in toks for k in ['fungi','ascomycota','basidiomycota']):
        return 'Fungi'
    if 'bacteria' in toks: return 'Bacteria'
    if 'archaea'  in toks: return 'Archaea'
    if 'eukaryota' in toks: return 'Eukaryota'
    return 'Unknown'

# Prefixes des identifiants de seed (Ensembl, WormBase, FlyBase...). Meme liste
# que Alignement_ESG.PREFIXES_SEED : une sequence dont l'identifiant commence par
# l'un d'eux vient d'une annotation de genome, donc porte un nom d'espece ; tout
# le reste vient du pool d'homologues et n'est connu qu'au genre.
PREFIXES_SEED = ("ENS", "Wb", "Fb", "G0", "Mg", "Pa",
                 "YD", "YE", "YG", "YJ", "YM")


def _compte_seed(table_csv):
    """Nombre de sequences de seed et nombre total dans une table d'organismes."""
    if not os.path.exists(table_csv):
        return 0, 0
    df = pd.read_csv(table_csv, sep="\t", dtype=str)
    if "GeneID" not in df.columns:
        return 0, 0
    ids = df["GeneID"].astype(str)
    return int(ids.str.startswith(PREFIXES_SEED).sum()), len(ids)


def controle_absence_de_seed(table_alt, table_can):
    """Avertit quand la forme absente d'un event n'a aucun appui de seed.

    CE QUE CA DETECTE. Les absences de SHIRE ont deux sources, et une seule porte
    un nom d'espece : le chemin alternatif de l'ESG, qui passe par filter_deletion
    (ALT_M_M) et produit seed_ALT. L'autre, le pool d'homologues, n'est etiquetee
    qu'au genre. Un event prepare sans forme absente perd donc toutes ses absences
    nommees sans qu'aucune etape n'echoue : les tables se construisent, l'arbre se
    construit, la datation sort un clade. Le seul signe visible est que les lignes
    au binome de species_to_ott.csv sont toutes en PRESENCE. D'ou cet avertissement.

    CE QUE CA COUTE. Un genre que seule une entree de seed documente n'apparait pas
    dans l'arbre : il ne devient pas ALT, il cesse d'etre une feuille, et b* est
    cherche sur un arbre plus petit. Sur les 54 MIC du jeu omicsMSA, 1 092 genres
    d'absence disparaissent ainsi, jusqu'a 80 pour un arbre de 445.

    POURQUOI UN AVERTISSEMENT ET NON UN ARRET. Parce que SHIRE sait dater dans cet
    etat : l'emergence est portee par les porteurs, pas par les absences. Mesure sur
    un event ou la forme absente passe de 154 a 1 sequence en gardant ses 7 porteurs,
    le clade d'emergence ne bouge pas ; et sur 49 events omicsMSA a 1e-4, rendre les
    absences ne deplace aucune emergence. Un event sans forme absente est donc moins
    bien contraint, pas indatable -- a l'appelant de juger.

    POUR LES MICRO-EXONS, la cause est connue et corrigible : thoraxe n'a pas de
    ligne d'event pour la cassette (le s-exon du micro-exon est propre a la requete
    et n'est jamais regroupe), donc AlternativePathGenes est vide. L'option
    --absence_flancs_adjacents d'Alignement_ESG derive alors la forme absente du
    path_table et cet avertissement disparait.

    LE TEST porte sur l'ASYMETRIE, pas sur la vacuite de la table ALT : un exon
    conserve chez tous les genres echantillonnes n'en produit legitimement aucune
    (voir enriched_can_alt), et le seed reste alors muet des deux cotes. On avertit
    quand le seed alimente la forme presente et pas du tout l'absente alors que des
    absences existent : signature d'un event defini par sa seule forme presente.
    """
    seed_alt, tot_alt = _compte_seed(table_alt)
    seed_can, tot_can = _compte_seed(table_can)
    if seed_can == 0 or seed_alt > 0 or tot_alt == 0:
        return seed_alt, seed_can
    print(
        "[WARN] La forme absente n'a aucune sequence de seed (%d sequences, toutes "
        "issues du pool) alors que la forme presente en a %d sur %d.\n"
        "  L'event a ete prepare sans forme absente : ases.txt ne porte ni "
        "AlternativePath ni GeneALT.\n"
        "  La datation se poursuit, mais les absences nommees au niveau espece "
        "manquent a l'arbre. Pour un micro-exon, voir --absence_flancs_adjacents."
        % (tot_alt, seed_can, tot_can))
    return seed_alt, seed_can


def create_combined_species_table(
    species_set_alt, species_set_can,
    output_file
):
    """
    Version simple (colonnes identiques à l’original) qui évite les confusions :
    - Une ligne par (Species, macroclade) en interne, MAIS on écrit Species tel quel.
    - Donc plusieurs lignes 'Species' identiques possibles, chacune avec sa taxo cohérente.
    Colonnes écrites : Species, Presence, GeneIDs_ALT, GeneIDs_CAN, full_taxonomy, et
    NCBI_taxid, le taxid de la majorité des séquences de la ligne, ou à égalité celui de
    la première accession (vide si la lignée vient de l'en-tête).
    """
    folder = os.path.dirname(output_file)
    alt_csv = os.path.join(folder, "gene_organism_table_alt.csv")
    can_csv = os.path.join(folder, "gene_organism_table_can.csv")

    gene_map_alt = defaultdict(list)   # key = (Species, Macro) -> [GeneID]
    gene_map_can = defaultdict(list)
    tax_map      = defaultdict(list)   # key = (Species, Macro) -> [tax strings]
    taxid_map    = defaultdict(dict)   # key = (Species, Macro) -> {GeneID: taxid NCBI}

    # Charger ALT
    if os.path.exists(alt_csv):
        df_alt = pd.read_csv(alt_csv, sep="\t", dtype=str)
        for _, row in df_alt.iterrows():
            sp  = str(row['Organism'])
            tax = str(row.get('full_taxonomy', 'Unknown'))
            macro = _infer_macroclade(tax)
            key = (sp, macro)
            gene_map_alt[key].append(str(row['GeneID']))
            if tax: tax_map[key].append(tax)
            if isinstance(row.get('NCBI_taxid'), str): taxid_map[key][str(row['GeneID'])] = row['NCBI_taxid']
    else:
        print(f"Warning: ALT metadata CSV not found: {alt_csv}")

    # Charger CAN
    if os.path.exists(can_csv):
        df_can = pd.read_csv(can_csv, sep="\t", dtype=str)
        for _, row in df_can.iterrows():
            sp  = str(row['Organism'])
            tax = str(row.get('full_taxonomy', 'Unknown'))
            macro = _infer_macroclade(tax)
            key = (sp, macro)
            gene_map_can[key].append(str(row['GeneID']))
            if tax: tax_map[key].append(tax)
            if isinstance(row.get('NCBI_taxid'), str): taxid_map[key][str(row['GeneID'])] = row['NCBI_taxid']
    else:
        print(f"Warning: CAN metadata CSV not found: {can_csv}")

    # Presence par (Species, Macro) — évite toute fusion inter-macro
    keys_alt = set(gene_map_alt.keys())
    keys_can = set(gene_map_can.keys())
    combined = {}
    for k in keys_alt:
        combined[k] = 'BOTH' if k in keys_can else 'ALT'
    for k in keys_can:
        if k not in combined:
            combined[k] = 'CAN'

    # Écriture (Species non modifié; plusieurs lignes possibles pour un même Species)
    with open(output_file, mode='w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(
            f,
            fieldnames=['Species', 'Presence', 'GeneIDs_ALT', 'GeneIDs_CAN', 'full_taxonomy', 'NCBI_taxid'],
            delimiter='\t'
        )
        writer.writeheader()
        # tri lisible : par Species puis Presence ; le macro-clade départage un genre présent
        # dans deux règnes, sinon leur ordre changerait d'un lancement à l'autre.
        order = {'CAN':0,'ALT':1,'BOTH':2}
        for (sp, macro), presence in sorted(combined.items(), key=lambda kv: (kv[0][0], order.get(kv[1], 9), kv[0][1])):
            gids_alt = ','.join(sorted(set(gene_map_alt.get((sp, macro), [])))) or 'NA'
            gids_can = ','.join(sorted(set(gene_map_can.get((sp, macro), [])))) or 'NA'
            taxes = ';'.join(sorted(set(tax_map.get((sp, macro), ['Unknown']))))
            writer.writerow({
                'Species': sp,                 # <— pas de suffixe, pas de macro ajouté
                'Presence': presence,
                'GeneIDs_ALT': gids_alt,
                'GeneIDs_CAN': gids_can,
                'full_taxonomy': taxes,
                'NCBI_taxid': next((t for t, _ in Counter(
                    t for _, t in sorted(taxid_map[(sp, macro)].items())).most_common(1)), '')
            })

    # Retour identique à avant n’est pas critique; on renvoie un dict (sp,macro)->Presence
    return combined



def clean_tree_and_format_tsv(newick_in, tsv_in, newick_out, tsv_out):
    """
    1) Charge et normalise les noms des feuilles (suppression suffixes, espaces, capitalisation).
    2) Normalise les noms du TSV de la même manière (Genre_espece).
    3) DEBUG – liste toutes les feuilles et celles qui ne sont pas dans le TSV.
    4) **Aucune** feuille n’est supprimée.
    5) Collapse les nœuds internes à 1 enfant.
    6) Sauvegarde l’arbre et le TSV nettoyés.
    """

    def normalize_species_name(name):
        # supprime suffixe décimal (_0.00000), remplace espaces/virgules par '_'
        name = re.sub(r'_[0-9]+\.[0-9]+$', '', name)
        name = re.sub(r'[ ,]+', '_', name)
        parts = name.split('_')
        if len(parts) >= 2:
            parts[0] = parts[0].capitalize()
            parts[1:] = [p.lower() for p in parts[1:]]
        return '_'.join(parts)

    # 1) Arbre + normalisation
    tree = Tree(newick_in, quoted_node_names=True, format=1)
    for leaf in tree.get_leaves():
        leaf.name = normalize_species_name(leaf.name)

    # 2) TSV + normalisation
    df = pd.read_csv(tsv_in, sep='\t')
    df['Species'] = df['Species'].apply(normalize_species_name)
    df.to_csv(tsv_out, sep='\t', index=False)

    # 3) DEBUG – avant prune (désactivé)
    keep = set(df['Species'])
    all_leaves = [leaf.name for leaf in tree.iter_leaves()]
    missing = [n for n in all_leaves if n not in keep]

    # 4) PRUNE DÉSACTIVÉ – on ne supprime aucune feuille

    # 5) Collapse nœuds à 1 enfant — sauvegarder le nom de racine avant
    root_name_backup = tree.get_tree_root().name
    for node in tree.traverse("postorder"):
        if not node.is_leaf() and len(node.children) == 1:
            child = node.children[0]
            child.dist += node.dist
            node.delete()
    # Restaurer le nom de racine si ETE3 l'a perdu pendant le collapse
    root = tree.get_tree_root()
    if not root.name and root_name_backup:
        root.name = root_name_backup

    # 6) Sauvegarde finale
    tree.write(outfile=newick_out, format=1)
    print(f"[INFO] Arbre nettoyé, sans prune, et collapse → {newick_out}")
    return tree, df

def format_tree_for_pastML(input_newick_path, output_newick_path):
    tree = Tree(input_newick_path, quoted_node_names=True, format=1)
    for node in tree.traverse():
        if not node.dist:
            node.dist = 0.00000
    for leaf in tree:
        leaf.name = leaf.name.replace(" ", "_")
        if not leaf.name.endswith(":0.00000"):
            leaf.name += ":0.00000"
    tree.write(outfile=output_newick_path, format=1)

def reconstruct_fitch_parsimony(final_nwk, output_tsv_path, output_folder, method="DELTRAN"):
    """
    Reconstruction par parcimonie de Fitch pour mutually exclusive exons.
    États : CAN, ALT, BOTH.
    Implémentation directe en Python — aucune dépendance externe.

    method : "DELTRAN"  — retarde les transitions vers les feuilles (défaut)
             "ACCTRAN"  — accélère les transitions vers la racine
             "DOWNPASS" — utilise directement le résultat Fitch bottom-up
    """
    STATES = ["CAN", "ALT", "BOTH"]

    tree = Tree(final_nwk, format=1)
    # Fitch n'utilise pas build_dated_tree : filtrage explicite ici, comme pour Sankoff.
    _prune_undatable_leaves(tree, label="fitch ")
    df = pd.read_csv(output_tsv_path, sep='\t', dtype=str)

    # Mapping species → état observé.
    # Si une espèce apparaît avec des états différents (macroclades distincts),
    # c'est qu'elle possède les deux formes → BOTH.
    # Sinon on prend l'état unique.
    species_state = {}
    for sp, group in df.groupby("Species"):
        states = set(group["Presence"])
        if len(states) == 1:
            species_state[sp] = states.pop()
        else:
            species_state[sp] = "BOTH"

    # Annoter les feuilles avec leur état observé
    for leaf in tree.get_leaves():
        leaf.add_feature("Presence", species_state.get(leaf.name, "ALT"))

    def leaf_counts(node):
        """Compte les feuilles par état dans le sous-arbre."""
        counts = {s: 0 for s in STATES}
        for leaf in node.get_leaves():
            s = species_state.get(leaf.name, "ALT")
            counts[s] += 1
        return counts

    def pick_state(candidate_set, node):
        """Choisit un état dans candidate_set : majorité des feuilles, puis ordre fixe pour les égalités."""
        counts = leaf_counts(node)
        return max(candidate_set, key=lambda s: (counts[s], STATES.index(s) * -1))

    # Passe 1 — bottom-up (Fitch)
    fitch = {}  # id(node) → frozenset d'états possibles
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            fitch[id(node)] = frozenset([node.Presence])
        else:
            child_sets = [fitch[id(c)] for c in node.children]
            inter = child_sets[0]
            for s in child_sets[1:]:
                inter = inter & s
            fitch[id(node)] = inter if inter else frozenset().union(*child_sets)

    # Passe 2 — top-down
    root = tree.get_tree_root()
    root.add_feature("Presence", pick_state(fitch[id(root)], root))

    for node in tree.traverse("preorder"):
        if node.is_root() or node.is_leaf():
            continue
        possible = fitch[id(node)]
        parent_state = node.up.Presence

        if method == "DELTRAN":
            # Retarde la transition : reste dans l'état du parent si possible
            state = parent_state if parent_state in possible else pick_state(possible, node)

        elif method == "ACCTRAN":
            # Accélère la transition : change d'état dès que possible
            non_parent = possible - {parent_state}
            state = pick_state(non_parent, node) if non_parent else parent_state

        else:  # DOWNPASS
            state = pick_state(possible, node)

        node.add_feature("Presence", state)

    # Écriture au même chemin que l'ancienne sortie PastML
    pastml_dir = os.path.join(output_folder, "final_tree_pastml")
    os.makedirs(pastml_dir, exist_ok=True)
    tree_out = os.path.join(pastml_dir, "named.tree_final_tree.nwk")
    tree.write(outfile=tree_out, format=1, features=["Presence"])
    print(f"[OK] Fitch {method} reconstruction written to {tree_out}")



def load_ott_mapping(csv_path):
    """Charge la table OTT ID à partir d’un fichier CSV avec vérification des en-têtes.
    Le nom de l'espèce est formaté pour que la première lettre du second mot soit en majuscule.
    """
    ott_map = {}
    try:
        with open(csv_path, 'r', encoding='utf-8') as csv_file:
            reader = csv.DictReader(csv_file)
            # Vérifier les en-têtes
            headers = reader.fieldnames
            print(f"[DEBUG] CSV headers: {headers}")
            if not headers:
                raise ValueError(f"CSV file '{csv_path}' is empty or has no headers.")
            
            species_col = None
            ott_col = None
            for h in headers:
                if h.lower() in ["species name", "species_name", "species"]:
                    species_col = h
                if h.lower() in ["ott id", "ott_id", "ottid"]:
                    ott_col = h
            
            if not species_col or not ott_col:
                raise ValueError(f"CSV file '{csv_path}' must contain 'Species Name' and 'OTT ID' (or similar) columns. Found: {headers}")
            
            for row in reader:
                species_name = row[species_col].strip()
                # Formater la première lettre du second mot en majuscule
                words = species_name.split()
                if len(words) >= 2:
                    words[1] = words[1][0].upper() + words[1][1:]
                    species_name = " ".join(words)
                ott_map[species_name] = row[ott_col]
            
            if not ott_map:
                raise ValueError(f"CSV file '{csv_path}' contains no valid rows.")
    except Exception as e:
        print(f"[ERROR] Failed to load OTT mapping from '{csv_path}': {str(e)}")
        raise
    print(f"[INFO] Loaded OTT mapping with {len(ott_map)} species.")
    return ott_map


def get_mrca_clade_offline(species1, species2, tree, ott_map):
    """
    Donne le nom du clade MRCA entre deux espèces, sans appel API.
    - species1, species2 : noms ('Pan troglodytes')
    - tree : arbre ETE déjà chargé
    - ott_map : dict { 'Pan troglodytes': '417950', ... }
    """
    mrca_node = tree.get_common_ancestor(species1, species2)
    # Correction ici : on prend le nom du nœud s’il existe, sinon on crée un nom à partir des deux feuilles
    clade_name = mrca_node.name
    if not clade_name or clade_name.strip() == "":
        clade_name = f"mrca_{species1}_{species2}"
    ott1 = ott_map.get(species1)
    ott2 = ott_map.get(species2)

    return {
        "clade_name": clade_name,
        "ott_ids": (ott1, ott2),
        "mrca_node": mrca_node
    }


def get_ncbi_id_from_ott_offline(ott_id: str, ott_csv_path: str) -> str:
    """
    Récupère le NCBI ID associé à un OTT ID depuis un fichier CSV local.
    Ne fait aucun appel API.
    """
    with open(ott_csv_path, newline="", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)
        for row in reader:
            if row["OTT ID"].strip() == str(ott_id).strip():
                return row["NCBI"].strip()
    
    print(f"[WARNING] No NCBI ID found for OTT ID {ott_id} in local table.")
    return None


def get_clade_age(species_ids_or_names):
    """
    Prend une liste d'identifiants NCBI (sous forme de chaînes) ou de noms scientifiques.
    Interroge l’API TimeTree pour obtenir l’âge du MRCA.
    Si l'un des identifiants est introuvable, retourne 'Unknown'.
    """
    base_url = "http://timetree.temple.edu/api/mrca/id/"
    query = "+".join(str(x).replace(" ", "+") for x in species_ids_or_names)
    url = f"{base_url}{query}/json"

    try:
        response = requests.get(url)
        response.raise_for_status()
        data = response.json()

        missing_ids = data.get("missing_ids", [])
        if missing_ids:
            print(f"[WARN] Identifiants manquants dans TimeTree : {missing_ids}")

        precomputed_age = data.get("precomputed_age")
        if precomputed_age is not None:
            return precomputed_age

        # Fallback : médiane des time_estimates (estimations d'études publiées)
        estimates = data.get("time_estimates") or []
        ages = [e.get("age") for e in estimates if isinstance(e, dict) and e.get("age") is not None]
        if ages:
            ages.sort()
            return ages[len(ages) // 2]

        return "Unknown"

    except requests.exceptions.RequestException as e:
        print(f"[ERROR] Échec de la requête à l'API TimeTree : {e}")
        return "Unknown"


def find_root_clade_and_age(newick_file, ott_csv_path, clade_name=None):
    """
    Trouve le clade racine (MRCA) et son âge estimé à partir d'un arbre newick et d'un CSV ott_to_csv enrichi.
    """
    # Charger le mapping Species -> OTT ID et Species -> NCBI ID
    df = pd.read_csv(ott_csv_path, sep='\t')
    df = df.dropna(subset=["Species", "OTT ID", "NCBI"])

    # Dictionnaires
    species_to_ott = dict(zip(df["Species"], df["OTT ID"].astype(str)))
    ott_to_ncbi = dict(zip(
        df["OTT ID"].astype(str),
        df["NCBI"].apply(lambda x: str(int(float(x))))
    ))

    # Charger l'arbre
    tree = Tree(newick_file, format=1)

    if clade_name:
        clade_node = tree.search_nodes(name=clade_name)
        if not clade_node:
            raise ValueError(f"Clade '{clade_name}' not found in the tree.")
        tree = clade_node[0]

    # Identifier deux espèces distantes (diamètre de l'arbre, double-sweep)
    if len(tree.get_leaves()) < 2:
        raise ValueError("Tree must contain at least two leaves to find a root clade.")
    leafA, _ = tree.get_farthest_leaf()
    leafB, _ = leafA.get_farthest_leaf()
    speciesA, speciesB = leafA.name, leafB.name

    # Clade label : utiliser directement le nom du nœud d'entrée s'il est connu
    clade_label = clade_name if clade_name else (tree.name if tree.name else "unnamed_clade")

    # Chercher les OTT + NCBI ID pour les deux espèces
    ottA = species_to_ott.get(speciesA)
    ottB = species_to_ott.get(speciesB)
    if not ottA or not ottB:
        raise ValueError(f"OTT ID not found for {speciesA if not ottA else speciesB}.")

    ncbiA = ott_to_ncbi.get(ottA)
    ncbiB = ott_to_ncbi.get(ottB)
    if not ncbiA or not ncbiB:
        raise ValueError(f"NCBI ID not found for OTT ID: {ottA if not ncbiA else ottB}.")

    # Récupérer l'âge avec TimeTree
    try:
        age = get_clade_age([ncbiA, ncbiB])  # Cette fonction doit être définie ailleurs
    except Exception as e:
        age = f"Unknown ({str(e)})"

    print("[RESULTS]")
    print(f"Species A: {speciesA} (OTT ID: {ottA}, NCBI ID: {ncbiA})")
    print(f"Species B: {speciesB} (OTT ID: {ottB}, NCBI ID: {ncbiB})")
    print(f"Clade Name (Root): {clade_label}")
    print(f"Estimated Age of Clade: {age} MYA")

    return clade_label, age


def detect_ancestral_and_emergence(tree_file, csv_ott, output_file, state1="ALT", state2="CAN", combined_state="BOTH"):
    """MEX dating, same layout as the cassette/skipped-exon output, with CAN
    and ALT forms added.

    For each form, the emergence node = MRCA of the leaves carrying it, with
    BOTH counted cumulatively (a BOTH leaf carries both forms, so it counts
    among the carriers of CAN AND of ALT).

    The form whose carrier-MRCA is the root is ancestral (present since the
    origin of the clade); the other form emerged later (non-root MRCA). The
    inference relies only on the leaves (reliable features), not on
    root.Presence (often not re-read by ete3).

    date.txt mirrors the cassette fields (Ancestral state / Clade ancestral /
    Date ancestral) then one emergence block per form (CAN, ALT).
    Returns the list of emergence node names (for the star marker).
    """
    tree = Tree(tree_file, format=1)
    root = tree.get_tree_root()

    def carriers(form):
        """Leaves carrying `form` (state == form OR state == BOTH, cumulative)."""
        out = []
        for lf in tree.get_leaves():
            pres = getattr(lf, "Presence", "") or ""
            if form in pres or combined_state in pres:
                out.append(lf)
        return out

    # Per-form MRCA + dating
    per_form = {}  # form -> dict(clade, age, node, is_root)
    for form in (state2, state1):  # CAN then ALT
        cs = carriers(form)
        if not cs:
            per_form[form] = dict(clade="Unknown", age="Unknown", node=None, is_root=False)
            continue
        node = cs[0] if len(cs) == 1 else tree.get_common_ancestor(cs)
        try:
            clade, age = _date_node(node, csv_ott)
        except Exception as e:
            clade, age = (node.name or "Unknown"), f"Unknown ({e})"
        per_form[form] = dict(clade=clade, age=age, node=node, is_root=(node is root))

    # Ancestral form = the one whose carrier-MRCA is the broader (older) clade,
    # i.e. an ancestor of the other form's MRCA. If the two MRCAs are the same
    # node, both forms root together (BOTH). If neither is an ancestor of the
    # other (sister clades), the ancestral state is ambiguous.
    can_n = per_form[state2]["node"]
    alt_n = per_form[state1]["node"]
    if can_n is None or alt_n is None:
        ancestral_state = state2 if alt_n is None else state1 if can_n is None else None
    elif can_n == alt_n:
        ancestral_state = combined_state
    elif can_n in alt_n.get_ancestors():
        ancestral_state = state2          # CAN spans a broader clade → ancestral
    elif alt_n in can_n.get_ancestors():
        ancestral_state = state1          # ALT spans a broader clade → ancestral
    else:
        ancestral_state = None            # sister clades → independent emergences

    # Root dating (ancestral clade/date), same fields as the cassette output
    try:
        clade_root, age_root = _date_node(root, csv_ott)
    except Exception as e:
        clade_root, age_root = (root.name or "unnamed_clade"), f"Unknown ({e})"

    # date.txt — cassette-style fields, one emergence block per form (CAN, ALT)
    emergence_names = []
    lines = [
        f"Ancestral state: {ancestral_state or 'Unknown'}",
        f"Clade ancestral: {clade_root}",
        f"Date ancestral: {age_root} MYA",
    ]
    for form in (state2, state1):  # CAN then ALT
        d = per_form[form]
        # the derived (emergence) form gets a star on the tree
        if form != ancestral_state and ancestral_state != combined_state and d["node"] is not None:
            emergence_names.append(d["node"].name)
        lines += [
            "",
            f"{form} form",
            f"Clade emergence: {d['clade']}",
            f"Date emergence: {d['age']} MYA",
        ]

    with open(output_file, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    return emergence_names


def render_annotated_tree(
    newick_file: str,
    output_image: str,
    emergence_node_names: list[str] | None = None,
    leaf_font_size: int = 300,
    legend_font_size: int = 800,
    dpi: int = 300,
    min_width: int = 20,       # branch width when only a few leaves
    max_width: int = 150,      # branch width when many leaves
    scale_leaves: int = 2000   # number of leaves that maps to max_width
):
    if not _ETE3_TREEVIEW:
        raise RuntimeError(
            "--render-full-tree needs ete3's tree viewer, which needs PyQt5: "
            "pip install PyQt5. Every other output is produced without it."
        )

    # 1) load tree and count
    tree = Tree(newick_file, format=1)
    n_leaves = len(tree.get_leaves())

    # 2) compute a branch_line_width linearly between min_width and max_width
    frac = min(1.0, n_leaves / scale_leaves)
    branch_line_width = int(min_width + (max_width - min_width) * frac)

    # 3) gather Presence states
    raw_states = {
        getattr(node, "Presence", None)
        for node in tree.traverse()
        if getattr(node, "Presence", None) is not None
    }
    # collapse ANY containing BOTH into just "BOTH"
    states = {("BOTH" if "BOTH" in st else st) for st in raw_states}

    # 4) fixed palette for ALT/CAN/BOTH
    fixed = {"ALT":"#ff9999","CAN":"#99ccff","BOTH":"#ccb3cc"}
    fixed_keys = [k for k in ("ALT","CAN","BOTH") if k in states]
    # dynamic for any others
    others = sorted(states - set(fixed_keys))
    cmap = plt.get_cmap("tab20", len(others))
    dynamic = {
        st: "#{:02x}{:02x}{:02x}".format(*[int(255*c) for c in cmap(i)[:3]])
        for i, st in enumerate(others)
    }
    color_mapping = {**{k:fixed[k] for k in fixed_keys}, **dynamic}

    # 5) style each node
    for node in tree.traverse():
        ns = NodeStyle()
        ns["size"] = 0
        ns["vt_line_width"] = ns["hz_line_width"] = branch_line_width
        ns["fgcolor"] = ns["vt_line_color"] = ns["hz_line_color"] = "black"

        st = getattr(node, "Presence", None)
        if st is not None:
            key = "BOTH" if "BOTH" in st else st
            if key in color_mapping:
                c = color_mapping[key]
                ns["fgcolor"] = ns["vt_line_color"] = ns["hz_line_color"] = c

        node.set_style(ns)

        # emergence marker
        if emergence_node_names and node.name in emergence_node_names:
            face = TextFace("★", fsize=leaf_font_size, fgcolor="darkorange")
            node.add_face(face, column=0, position="branch-top")

    # 6) build TreeStyle with legend
    ts = TreeStyle()
    ts.mode = "c"
    ts.show_leaf_name = False

    ts.title.add_face(TextFace("Annotated Tree (Presence)", fsize=leaf_font_size), column=0)
    ts.title.add_face(TextFace("   Legend:", fsize=legend_font_size), column=0)

    # only show ALT/CAN/BOTH if present
    for key in fixed_keys:
        rect = RectFace(legend_font_size*0.8, legend_font_size*0.8,
                        fgcolor=fixed[key], bgcolor=fixed[key])
        txt  = TextFace(f"  {key}", fsize=legend_font_size)
        ts.title.add_face(rect, column=0)
        ts.title.add_face(txt, column=0)

    # then any dynamic states
    for key in others:
        rect = RectFace(legend_font_size*0.8, legend_font_size*0.8,
                        fgcolor=dynamic[key], bgcolor=dynamic[key])
        txt  = TextFace(f"  {key}", fsize=legend_font_size)
        ts.title.add_face(rect, column=0)
        ts.title.add_face(txt, column=0)

    # 7) leaf labels
    for leaf in tree:
        lf = TextFace(leaf.name, fsize=leaf_font_size)
        leaf.add_face(lf, column=0, position="branch-right")

    # 8) render width scales with number of leaves too
    width = max(2000, n_leaves * 10)
    tree.render(output_image, w=width, tree_style=ts, dpi=dpi)



def resolve_ott_dir(ott_dir: str = None, timetree_dir: str = None):
    """Localise taxonomy.tsv / synonyms.tsv d'une release Open Tree.

    Source, par ordre : --ott_dir, la variable d'environnement SHIRE_OTT_DIR,
    puis un sous-dossier de <timetree_dir>/ott_data (les deux jeux de reference
    sont souvent deposes cote a cote). Pas de chemin en dur : il depend de la
    machine, et une mauvaise taxonomie donne un arbre faux sans rien casser
    visiblement."""
    candidate = (ott_dir or os.environ.get("SHIRE_OTT_DIR", "")).strip()

    if not candidate and timetree_dir:
        beside = os.path.join(timetree_dir, "ott_data")
        if os.path.isdir(beside):
            for name in sorted(os.listdir(beside)):
                release = os.path.join(beside, name)
                if (os.path.isfile(os.path.join(release, "taxonomy.tsv"))
                        and os.path.isfile(os.path.join(release, "synonyms.tsv"))):
                    print(f"[INFO] Open Tree taxonomy taken from {release}")
                    candidate = release
                    break

    if not candidate:
        sys.exit(
            "[ERROR] Open Tree taxonomy not configured.\n"
            "        Pass --ott_dir <dir> (Nextflow: --ott_dir), set SHIRE_OTT_DIR, or put the\n"
            "        release under <timetree_dir>/ott_data/.\n"
            "        The directory holds taxonomy.tsv and synonyms.tsv from an Open Tree\n"
            "        of Life taxonomy release; ott3.7 was used for the published runs.\n"
            "        https://tree.opentreeoflife.org/about/taxonomy-version"
        )
    taxonomy_tsv_path = os.path.join(candidate, "taxonomy.tsv")
    synonyms_tsv_path = os.path.join(candidate, "synonyms.tsv")
    missing = [os.path.basename(p) for p in (taxonomy_tsv_path, synonyms_tsv_path)
               if not os.path.isfile(p)]
    if missing:
        sys.exit(f"[ERROR] {candidate} does not contain {', '.join(missing)} "
                 f"(expected an unpacked Open Tree taxonomy release).")
    return taxonomy_tsv_path, synonyms_tsv_path


def fetch_ott_ids_from_combined_table(
    combined_table_path: str,
    output_csv_path: str,
    genus_mandatory: bool = False,         # Deprecated old behavior: genus-only lookup first
    skip_metagenome: bool = False,         # optional: if True, metagenome rows get empty OTT/taxo/NCBI
    ott_dir: str = None,
    timetree_dir: str = None
) -> pd.DataFrame:
    taxonomy_tsv_path, synonyms_tsv_path = resolve_ott_dir(ott_dir, timetree_dir)

    name_to_ott, synonym_to_ott, ott_to_parent, ott_to_name = \
        load_local_ott_data(taxonomy_tsv_path, synonyms_tsv_path)

    taxonomy_df = pd.read_csv(
        taxonomy_tsv_path, sep=r"\t\|\t", engine="python", quoting=csv.QUOTE_NONE, dtype=str, header=0
    )
    taxonomy_df.columns = taxonomy_df.columns.str.strip().str.lower()

    # Map OTT -> NCBI (from sourceinfo)
    ott_to_ncbi = {}
    for _, trow in taxonomy_df.iterrows():
        uid = trow['uid']
        sourceinfo = trow.get('sourceinfo', "") or ""
        ncbi_id = ""
        for token in sourceinfo.split(','):
            token = token.strip()
            if token.startswith("ncbi:"):
                ncbi_id = token.split(":", 1)[1]
                break
        ott_to_ncbi[uid] = ncbi_id

    combined_df = pd.read_csv(combined_table_path, sep="\t", dtype={"NCBI_taxid": str})
    taxids = combined_df.pop("NCBI_taxid").fillna("") if "NCBI_taxid" in combined_df.columns else None
    ncbi = _ncbi_taxonomy(timetree_dir) if taxids is not None and taxids.any() else None
    enriched_rows = []

    def _normalize_query(s: str) -> str:
        s = re.sub(r'\(.*?\)', '', str(s)).strip()
        return " ".join(tok.lower() for tok in s.replace("_", " ").split())

    def _split_genus_species(species_label: str):
        toks = _normalize_query(species_label).split()
        genus = toks[0] if len(toks) >= 1 else ""
        species = toks[1] if len(toks) >= 2 else ""
        return genus, species

    def _collect_matches(query_label: str):
        found = []
        if query_label in name_to_ott:
            for ott_id in name_to_ott[query_label]:
                found.append((ott_id, "exact"))
        if query_label in synonym_to_ott:
            for ott_id in synonym_to_ott[query_label]:
                found.append((ott_id, "synonym"))
        return found

    def _anthropocentric_score(lineage_names: list[str]) -> int:
        """
        Score élevé = candidat taxonomiquement plus proche de la lignée humaine.
        Utilisé uniquement comme tie-break en cas d'ambiguïté résiduelle.
        """
        if not lineage_names:
            return 0
        norm = {str(x).strip().lower().replace(" ", "_") for x in lineage_names if str(x).strip()}
        # Du plus anthropocentré au plus général.
        anchors = [
            "homo_sapiens", "homo", "homininae", "hominidae", "hominoidea",
            "catarrhini", "simiiformes", "haplorrhini", "primates",
            "primatomorpha", "euarchontoglires", "boreoeutheria", "eutheria",
            "theria", "mammalia", "amniota", "tetrapoda", "sarcopterygii",
            "euteleostomi", "teleostomi", "gnathostomata", "vertebrata",
            "craniata", "chordata", "deuterostomia", "bilateria", "eumetazoa",
            "metazoa", "holozoa", "opisthokonta", "eukaryota",
            "cellular_organisms", "life",
        ]
        max_score = len(anchors)
        for i, anchor in enumerate(anchors):
            if anchor in norm:
                return max_score - i
        return 0

    def _truncate_lineage_to_genus(lineage_names: list[str]) -> list[str]:
        """
        Keep lineage starting at genus after OTT resolution:
        - force first token to Genus
        - drop intermediate fine-grained ranks (tokens that contain "_")
          until first clade token without "_"
        - keep higher taxonomy untouched, with explicit protection around
          cellular_organisms (at least two levels before it).
        Example:
          Mus;Mus_subgenus_Mus;Mus;Murinae;Muridae -> Mus;Murinae;Muridae
        """
        if not lineage_names:
            return lineage_names

        cleaned = [str(x).strip() for x in lineage_names if str(x).strip()]
        if not cleaned:
            return []

        first = cleaned[0]
        genus = re.split(r"[ _]+", first)[0].strip() if first else ""
        if not genus:
            return cleaned

        remainder = cleaned[1:]
        lower_genus = genus.lower()

        # Protect very high-level taxonomy around cellular_organisms.
        # If present in remainder, do not trim from two levels before it.
        cellular_idx = None
        for i, tok in enumerate(remainder):
            tok_norm = tok.replace(" ", "_").lower()
            if tok_norm == "cellular_organisms":
                cellular_idx = i
                break
        protected_start = max(0, cellular_idx - 2) if cellular_idx is not None else None

        start = 0
        while start < len(remainder):
            token = remainder[start]
            token_norm = token.replace(" ", "_")
            token_low = token_norm.lower()

            # If we reached protected high-level zone, stop trimming.
            if protected_start is not None and start >= protected_start:
                break

            # Remove duplicated genus right after the first rank.
            if token_low == lower_genus:
                start += 1
                continue

            # Skip fine-grained ranks that still contain "_".
            if "_" in token_norm:
                start += 1
                continue

            # First non-underscore clade reached.
            break

        trimmed = remainder[start:]
        while trimmed and trimmed[0].replace(" ", "_").lower() == lower_genus:
            trimmed.pop(0)

        return [genus] + trimmed

    for idx, row in combined_df.iterrows():
        raw_name = row["Species"]
        taxonomy = row.get("full_taxonomy", "")  # e.g. tokens separated by ':'
        # Pas de lignee dans l'en-tete d'un MSA ColabFold : celle du taxid en tient lieu
        # et departage les homonymes (Eutheria, clade de mammiferes et genre de coleoptere).
        ncbi_lineage = ncbi.names(taxids[idx]) if ncbi else []
        if ncbi_lineage:
            taxonomy = ":".join(x.replace(":", " ") for x in ncbi_lineage)

        # ----------------------------
        # Build query name
        # ----------------------------
        genus, species = _split_genus_species(raw_name)
        is_metagenome = (species == "metagenome")

        if skip_metagenome and is_metagenome:
            row["OTT ID"] = ""
            row["taxo_otol"] = ""
            row["NCBI"] = ""
            enriched_rows.append(row)
            continue

        # Always query OTT with the normalized full species label first.
        # Optional fallback to genus-only happens only if full-species lookup has no hits.
        full_q_lower = _normalize_query(raw_name)
        # Un virus n'a pas de position dans l'arbre des especes.
        matches = [] if "Viruses" in ncbi_lineage else _collect_matches(full_q_lower)
        if not matches and genus_mandatory and genus and not is_metagenome:
            matches = _collect_matches(genus)

        # ----------------------------
        # Collect candidates from OTT (name + synonym)
        # ----------------------------
        # Tie-break based on "full_taxonomy" overlap (if present).
        def _norm_taxon_token(x: str) -> str:
            return str(x).strip().lower().replace(" ", "_")

        invalid_small = {"unknown", "na", "none", "null", "nan"}
        lineage_full = [x for x in str(taxonomy).split(":") if str(x).strip()] if taxonomy else []
        tokens_norm = [
            tok for tok in (_norm_taxon_token(x) for x in lineage_full)
            if tok and tok not in invalid_small
        ]

        # Matching policy:
        # - >=2 informative taxonomy tokens: enforce non-first-token lineage consistency
        # - 0 informative taxonomy tokens: allow species-only fallback
        # - 1 informative token: too ambiguous, keep strict rejection
        require_lineage_guard = len(tokens_norm) >= 2
        allow_species_only_fallback = len(tokens_norm) == 0

        # Try from the end of small lineage back to the beginning, but never use the first token.
        # If nothing matches beyond first token, candidate is rejected.
        candidate_tokens = []
        seen_small = set()
        for tok in reversed(tokens_norm[1:]):
            if tok in seen_small:
                continue
            candidate_tokens.append(tok)
            seen_small.add(tok)

        selected_id = None

        if matches:
            # Score each candidate:
            # 1) overlap with provided taxonomy tokens (your current logic)
            # 2) bonus if OTT label contains the species epithet
            # 3) anthropocentric tie-break (closest to human lineage)
            scores = []
            for ott_id_cand, mtype in matches:
                lineage_raw = get_lineage(ott_id_cand, ott_to_parent, ott_to_name)
                lineage_norm = {_norm_taxon_token(x) for x in lineage_raw if str(x).strip()}

                # Guardrail when a small lineage is available:
                # at least one non-first token must match the OTT lineage.
                if require_lineage_guard and not candidate_tokens:
                    continue
                if require_lineage_guard and not any(tok in lineage_norm for tok in candidate_tokens):
                    continue
                # If we only have a single taxonomy token, keep strict rejection
                # (avoid selecting candidates on first-token-only signal).
                if (not require_lineage_guard) and (not allow_species_only_fallback):
                    continue

                overlap = lineage_norm & set(tokens_norm)
                overlap_n = len(overlap)
                anthropo = _anthropocentric_score(lineage_raw)

                bonus = 0
                if (not is_metagenome) and species:
                    ott_label = (ott_to_name.get(ott_id_cand, "") or "").lower()
                    # species disambiguation: only as a BONUS, never as a primary query
                    if species in ott_label:
                        bonus = 1

                # sorting keys: overlap first, then bonus, then prefer exact over synonym
                exact_pref = 1 if mtype == "exact" else 0
                scores.append((ott_id_cand, mtype, overlap_n, bonus, exact_pref, anthropo, overlap))

            if not scores:
                # No candidate/synonym satisfied lineage consistency.
                selected_id = None
            else:
                # sort: highest overlap, then bonus, then exactness, then anthropocentric score
                scores_sorted = sorted(scores, key=lambda x: (x[2], x[3], x[4], x[5]), reverse=True)

                best_overlap = scores_sorted[0][2]
                best_bonus = scores_sorted[0][3]
                best_exact = scores_sorted[0][4]
                best_anthropo = scores_sorted[0][5]

                # Keep candidates tied on overlap+bonus+exactness+anthropocentric score.
                best_candidates = [
                    s for s in scores_sorted
                    if (s[2], s[3], s[4], s[5]) == (best_overlap, best_bonus, best_exact, best_anthropo)
                ]

                if len(best_candidates) == 1:
                    selected_id = best_candidates[0][0]
                else:
                    # If still tied, prefer exact over synonym if possible
                    exacts = [s for s in best_candidates if s[1] == "exact"]
                    tied = exacts if exacts else best_candidates
                    # Stable deterministic fallback.
                    selected_id = sorted([s[0] for s in tied])[0]

        # ----------------------------
        # Write results
        # ----------------------------
        if selected_id:
            lineage_sel = get_lineage(selected_id, ott_to_parent, ott_to_name)
            # Important: truncate to genus ONLY after OTT lookup.
            lineage_sel = _truncate_lineage_to_genus(lineage_sel)
            row["OTT ID"] = selected_id
            row["taxo_otol"] = ";".join(x.replace(" ", "_") for x in lineage_sel)
            row["NCBI"] = ott_to_ncbi.get(selected_id, "")
        else:
            row["OTT ID"] = ""
            row["taxo_otol"] = ""
            row["NCBI"] = ""

        enriched_rows.append(row)

    enriched_df = pd.DataFrame(enriched_rows)
    enriched_df.to_csv(output_csv_path, sep="\t", index=False)
    return enriched_df


def _id_aliases_for_mapping(raw_id: str) -> list[str]:
    seq_id = str(raw_id or "").strip().lstrip(">")
    if not seq_id:
        return []
    aliases = {seq_id}
    if seq_id.startswith("UniRef100_"):
        aliases.add(seq_id.split("_", 1)[1])
    if "|" in seq_id:
        aliases.add(seq_id.split("|")[-1].strip())
    if "_" in seq_id:
        aliases.add(seq_id.split("_")[-1].strip())
    return [a for a in aliases if a]


def _build_lineage_maps_from_ott(df_ott: pd.DataFrame) -> tuple[dict, dict]:
    can_col = "GeneIDs_CAN" if "GeneIDs_CAN" in df_ott.columns else None
    alt_col = "GeneIDs_ALT" if "GeneIDs_ALT" in df_ott.columns else None
    tax_col = "taxo_otol" if "taxo_otol" in df_ott.columns else ("full_taxonomy" if "full_taxonomy" in df_ott.columns else None)

    can_map = {}
    alt_map = {}
    if tax_col is None:
        return can_map, alt_map

    for _, row in df_ott.iterrows():
        lineage = str(row.get(tax_col, "") or "").strip()
        if not lineage or lineage.lower() in {"nan", "none", "null"}:
            continue

        if can_col is not None:
            raw_ids_can = str(row.get(can_col, "") if not pd.isna(row.get(can_col, "")) else "")
            for token in re.split(r"[,\|]", raw_ids_can):
                token = token.strip()
                if not token:
                    continue
                for alias in _id_aliases_for_mapping(token):
                    can_map.setdefault(alias, lineage)

        if alt_col is not None:
            raw_ids_alt = str(row.get(alt_col, "") if not pd.isna(row.get(alt_col, "")) else "")
            for token in re.split(r"[,\|]", raw_ids_alt):
                token = token.strip()
                if not token:
                    continue
                for alias in _id_aliases_for_mapping(token):
                    alt_map.setdefault(alias, lineage)
    return can_map, alt_map


def _lookup_lineage_by_geneid(gene_id: str, primary_map: dict, secondary_map: dict) -> str:
    for alias in _id_aliases_for_mapping(gene_id):
        if alias in primary_map:
            return primary_map[alias]
        if alias in secondary_map:
            return secondary_map[alias]
    return ""


def enriched_can_alt(csv_path, msa_path, ott_to_csv_path, output_path, table_kind=None):
    # Un des deux jeux peut etre VIDE : un exon detecte chez tous les genres
    # echantillonnes ne produit aucune sequence ABSENCE, donc pas de
    # gene_organism_table_alt.csv. Ce n'est pas une erreur (conservation totale),
    # mais l'absence du fichier faisait echouer toute la datation. On ecrit alors
    # une table vide avec les bonnes colonnes et on continue.
    if not os.path.exists(csv_path):
        print(f"[INFO] {csv_path} absent (jeu {table_kind or '?'} vide) -> table enrichie vide")
        pd.DataFrame(columns=["GeneID", "Organism", "full_taxonomy"]).to_csv(
            output_path, sep="\t", index=False)
        return
    df_input = pd.read_csv(csv_path, sep='\t')
    df_ott = pd.read_csv(ott_to_csv_path, sep='\t')
    if "GeneID" not in df_input.columns:
        raise ValueError(f"Missing 'GeneID' in {csv_path}")

    can_map, alt_map = _build_lineage_maps_from_ott(df_ott)
    kind = (table_kind or "").strip().lower()
    if not kind:
        base = os.path.basename(str(csv_path)).lower()
        if "can" in base:
            kind = "can"
        elif "alt" in base:
            kind = "alt"

    if kind == "can":
        primary, secondary = can_map, alt_map
    elif kind == "alt":
        primary, secondary = alt_map, can_map
    else:
        primary, secondary = can_map, alt_map

    df_input["all_lineage"] = df_input["GeneID"].apply(
        lambda gid: _lookup_lineage_by_geneid(str(gid), primary, secondary)
    ).fillna("")

    missing = int((df_input["all_lineage"].astype(str).str.strip() == "").sum())
    if missing > 0:
        print(f"[WARN] {os.path.basename(str(csv_path))}: {missing} rows without lineage mapping by GeneID")

    df_input.drop(columns=["full_taxonomy"], inplace=True, errors='ignore')
    df_input.to_csv(output_path, sep='\t', index=False)


# Ages de la lignée humaine en MYA — source : TimeTree of Life (timetree.org), timeline Homo sapiens
_HUMAN_LINEAGE_AGES: dict = {
    "cellular_organisms": 4250.0,
    "Eukaryota": 1598.0,
    "Opisthokonta": 1275.0,
    "Metazoa": 758.0,
    "Eumetazoa": 743.0,
    "Bilateria": 708.0,
    # Deuterostomia manquait, et son absence produisait une INVERSION D'AGE :
    # le repli (lookup TTOL par nom) tombe sur le noeud etiquete 33511, qui
    # ne porte que 791 feuilles et NE CONTIENT PAS Chordata -- l'etiquette
    # est posee sur Ambulacraria, pas sur Deuterostomia. Sa profondeur,
    # 581,1 Ma, est donc celle d'un clade PLUS RECENT que Chordata (588,5),
    # d'ou un ancetre plus jeune que son descendant et une branche negative.
    # 635 Ma est la profondeur du vrai noeud, le MRCA des 791 ambulacraires
    # et des 38 616 chordes : un noeud anonyme de 39 409 feuilles a 634,7 Ma,
    # entre Bilateria (707,6) et Chordata (588,5).
    # Derive du MEME arbre que les autres entrees, et par la meme mesure :
    # l'audit OMIC_to_VastDB/scripts/72_audit_ages_lignee.py reproduit les 25
    # valeurs deja presentes a moins de 1 Ma chacune avant de deriver
    # celle-ci, et refuse de conclure si ce controle echoue.
    "Deuterostomia": 635.0,
    "Chordata": 588.0,
    "Vertebrata": 563.0,
    "Gnathostomata": 462.0,
    "Euteleostomi": 429.0,
    "Sarcopterygii": 415.0,
    "Dipnotetrapodomorpha": 408.0,
    "Tetrapoda": 352.0,
    "Amniota": 319.0,
    "Mammalia": 180.0,
    "Theria": 160.0,
    "Eutheria": 99.0,
    "Boreoeutheria": 94.0,
    "Euarchontoglires": 87.0,
    "Primates": 74.0,
    "Haplorrhini": 69.0,
    "Simiiformes": 43.0,
    "Catarrhini": 29.0,
    "Hominoidea": 19.0,
    "Hominidae": 15.0,
    "Homininae": 9.0,
}

_NCBI_SPECIES_CACHE = {}


def _expand_to_species(ncbi: str) -> list:
    """Retourne [ncbi] + jusqu'à 3 NCBI IDs d'espèces enfants (via NCBI eutils)."""
    if ncbi in _NCBI_SPECIES_CACHE:
        return _NCBI_SPECIES_CACHE[ncbi]
    result = [ncbi]
    try:
        url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
               f"?db=taxonomy&term=txid{ncbi}[Subtree]+AND+species[rank]"
               f"&retmode=json&retmax=15")
        r = requests.get(url, timeout=8)
        r.raise_for_status()
        ids = r.json().get("esearchresult", {}).get("idlist", [])
        result = [ncbi] + [i for i in ids if i != ncbi]
    except Exception:
        pass
    _NCBI_SPECIES_CACHE[ncbi] = result
    return result


# Index TimeTree exposés par build_dated_tree pour que _date_node_dated puisse
# lire l'âge d'un clade PAR SON NOM dans la référence (name -> NCBI -> nœud TTOL),
# au lieu de la profondeur de l'arbre de gène (en partie interpolée).
_TT_NAME_TO_NCBI = None
_GENUS_LINEAGE = {}
_TT_TTOL_IDX = None


def _clade_age_by_name(name):
    """Âge de divergence d'un clade nommé, lu dans TTOL (nom -> NCBI -> nœud TTOL
    -> profondeur). Renvoie None si non trouvé, ou si l'âge est ~0 (clade réduit
    à un tip dans TTOL = non datable)."""
    if not name or _TT_NAME_TO_NCBI is None or _TT_TTOL_IDX is None:
        return None
    ncbi = _TT_NAME_TO_NCBI.get(name)
    if not ncbi or ncbi not in _TT_TTOL_IDX:
        return None
    try:
        age = _TT_TTOL_IDX[ncbi].get_farthest_leaf(topology_only=False)[1]
        return age if (age and age > 0.0) else None
    except Exception:
        return None


def _date_node_dated(ete_node):
    """Âge REPORTÉ d'un nœud d'émergence — lu par NOM dans la référence, JAMAIS
    par la profondeur de l'arbre de gène (qui est en partie interpolée/simulée et
    donne des artefacts, ex. Corvidae=0 via un MRCA dégénéré sur des doublons de
    genre).

    Priorité :
      1) dict canonique _HUMAN_LINEAGE_AGES (backbone humain),
      2) sinon lookup TTOL par nom (name -> NCBI -> nœud TTOL -> âge),
      3) sinon 'Unknown'.

    La RECONSTRUCTION (choix de b*) est inchangée : Hard Dollo utilise toujours
    les longueurs de branche. Cette fonction ne fait que REPORTER l'âge du clade
    déjà choisi -> les clades d'émergence ne bougent pas, seuls les âges.
    Retourne (clade_label, age_mya | 'Unknown').
    """
    clade_label = ete_node.name if ete_node.name else "unnamed_clade"
    if not ete_node.name:
        # Un noeud anonyme est nomme par le DERNIER ANCETRE COMMUN des lignees
        # taxonomiques de ses feuilles. L'ancien repli prenait le premier descendant
        # interne nomme en preorder, ce qui retourne une branche fille quand le noeud
        # est une vraie bifurcation (vu : Chondrichthyes rapporte pour un noeud
        # Gnathostomata). Le LCA ne depend d'aucun ordre de parcours.
        lins = [_GENUS_LINEAGE.get(str(l.name).split("_")[0]) for l in ete_node.get_leaves()]
        lins = [x for x in lins if x]
        if lins:
            common = set(lins[0]).intersection(*(set(x) for x in lins[1:])) if len(lins) > 1 else set(lins[0])
            for tax in lins[0]:
                if tax in common:
                    clade_label = tax
                    break
        if clade_label == "unnamed_clade":
            for _n in ete_node.traverse("preorder"):
                if _n is ete_node:
                    continue
                if _n.name and not _n.is_leaf():
                    clade_label = _n.name
                    break
    # 1) dict canonique (exact, puis normalisé espaces->underscores/casse pour
    #    "Cellular organisms" -> "cellular_organisms").
    if clade_label in _HUMAN_LINEAGE_AGES:
        return clade_label, round(float(_HUMAN_LINEAGE_AGES[clade_label]), 1)
    _norm = clade_label.strip().replace(" ", "_").lower()
    for _k, _v in _HUMAN_LINEAGE_AGES.items():
        if _k.lower() == _norm:
            return clade_label, round(float(_v), 1)
    # 2) lookup TTOL par nom du clade
    age = _clade_age_by_name(clade_label)
    if age is not None:
        return clade_label, round(float(age), 1)
    # 3) sinon : Unknown (pas de profondeur d'arbre bricolé, pas de faux 0)
    return clade_label, "Unknown"


def _date_node(ete_node, ott_csv_path):
    """
    Date un nœud ETE3.
    Priorité : (1) dict _HUMAN_LINEAGE_AGES, (2) TimeTree par nom de clade,
    (3) TimeTree par paires de feuilles (double-sweep).
    Retourne (clade_label, age).
    """
    # 1) Lookup direct dans le dictionnaire des âges de la lignée humaine
    if ete_node.name and ete_node.name in _HUMAN_LINEAGE_AGES:
        return ete_node.name, _HUMAN_LINEAGE_AGES[ete_node.name]

    # Determine clade label — unnamed → premier descendant interne nommé (pour la root)
    if ete_node.name:
        clade_label = ete_node.name
    else:
        clade_label = "unnamed_clade"
        for _n in ete_node.traverse("preorder"):
            if _n is ete_node:
                continue
            if _n.name and not _n.is_leaf():
                clade_label = _n.name
                break

    # 2) _HUMAN_LINEAGE_AGES via clade_label (couvre unnamed root → premier enfant nommé)
    if clade_label in _HUMAN_LINEAGE_AGES:
        return clade_label, _HUMAN_LINEAGE_AGES[clade_label]

    # 3) Paires de feuilles — uniquement si le nœud est nommé
    if not ete_node.name:
        return clade_label, "Unknown"

    df = pd.read_csv(ott_csv_path, sep='\t')
    df = df.dropna(subset=["Species", "OTT ID", "NCBI"])
    species_to_ott = dict(zip(df["Species"], df["OTT ID"].astype(str)))
    # Conversion float→int→str pour éviter "38526.0" (pandas lit les colonnes avec NaN comme float64)
    ott_to_ncbi = dict(zip(
        df["OTT ID"].astype(str),
        df["NCBI"].apply(lambda x: str(int(float(x))))
    ))
    leaves = ete_node.get_leaves()
    if len(leaves) < 2:
        return clade_label, "Unknown"

    leafA, _ = ete_node.get_farthest_leaf()
    leafB, _ = leafA.get_farthest_leaf()

    tried = set()
    candidates = [(leafA, leafB)] + [(l, leafB) for l in leaves] + [(leafA, l) for l in leaves]
    for lA, lB in candidates:
        if lA.name == lB.name:
            continue
        key = tuple(sorted([lA.name, lB.name]))
        if key in tried:
            continue
        tried.add(key)
        ottA = species_to_ott.get(lA.name)
        ottB = species_to_ott.get(lB.name)
        if not ottA or not ottB:
            continue
        ncbiA = ott_to_ncbi.get(ottA)
        ncbiB = ott_to_ncbi.get(ottB)
        if not ncbiA or not ncbiB:
            continue
        for na in _expand_to_species(ncbiA):
            for nb in _expand_to_species(ncbiB):
                age = get_clade_age([na, nb])
                if age != "Unknown":
                    return clade_label, age
    return clade_label, "Unknown"


def _find_timetree_files(timetree_dir: str) -> dict | None:
    tt5   = os.path.join(timetree_dir, "Time_tree", "TimeTree v5 Final.nwk")
    ttol  = os.path.join(timetree_dir, "Time_tree",
                         "TTOL v5.1 Species Tree - Internal NCBI ID Labelled.nwk")
    names = os.path.join(timetree_dir, "ncbi_taxonomy", "names.dmp")
    if all(os.path.isfile(f) for f in [tt5, ttol, names]):
        return {"tt5": tt5, "ttol": ttol, "names_dmp": names}
    missing = [f for f in [tt5, ttol, names] if not os.path.isfile(f)]
    print(f"[WARN] TimeTree files missing: {missing}")
    return None


def _load_timetree_indexes(tt_files: dict):
    """Load TT5 genus index, TTOL NCBI index, and names.dmp → NCBI map. Returns (ttol_idx, genus_to_ttleaf, name_to_ncbi)."""
    print("[INFO] Loading TimeTree indexes (this may take a moment)...")

    tt_ttol = Tree(tt_files["ttol"], format=1)
    ttol_idx = {}
    for nd in tt_ttol.traverse():
        name = (nd.name or "").strip("'\"")
        if name.isdigit():
            ttol_idx[name] = nd

    tt_v5 = Tree(tt_files["tt5"], format=1)
    genus_to_ttleaf = {}
    # All TT5 occurrences of each genus name. A name with several occurrences in
    # distant clades is the signature of a homonym (e.g. Calamus, a fish genus in
    # Sparidae but also a palm genus in Arecaceae); strategy 3 uses this list to
    # pick the occurrence consistent with the surrounding genera.
    genus_to_ttleaves = {}
    for leaf in tt_v5.get_leaves():
        genus = leaf.name.strip("'").split("_")[0]
        if genus not in genus_to_ttleaf:
            genus_to_ttleaf[genus] = leaf
        genus_to_ttleaves.setdefault(genus, []).append(leaf)
        full = leaf.name.strip("'")
        if "_" not in full:
            genus_to_ttleaf[full] = leaf

    # Homonyms: when a scientific name maps to several NCBI ids, keep the one that
    # is in TTOL with the most descendants (biologically the right clade).
    _name_candidates = defaultdict(list)
    with open(tt_files["names_dmp"], encoding="utf-8") as fh:
        for line in fh:
            parts = [p.strip() for p in line.split("|")]
            if len(parts) >= 4 and parts[3] == "scientific name":
                _name_candidates[parts[1]].append(parts[0])
    name_to_ncbi = {}
    for nm, ids in _name_candidates.items():
        if len(ids) == 1:
            name_to_ncbi[nm] = ids[0]
        else:
            name_to_ncbi[nm] = max(
                ids, key=lambda nid: len(ttol_idx[nid].get_leaves()) if nid in ttol_idx else -1)

    print(f"[INFO] TTOL index: {len(ttol_idx)} nodes | TT5 genera: {len(genus_to_ttleaf)} | names.dmp: {len(name_to_ncbi)}")
    return ttol_idx, genus_to_ttleaf, genus_to_ttleaves, name_to_ncbi, tt_v5, tt_ttol


# Taxons non datables : virus (transfert horizontal, pas de position dans l'arbre
# cellulaire), metagenomes, constructions synthetiques et regroupements NCBI non
# resolus. Les garder comme feuilles les place a la racine ou fabrique une fausse
# presence profonde. Le filtre TimeTree les elimine deja pour les arbres au genre
# (omicsMSA), mais pas pour les arbres a l'espece (ColabFold), ou ils subsistent
# (ex. Bird_metagenome compte PRESENT sur HsaEX0056040).
_UNDATABLE_RE = re.compile(
    r"(?:"
    r"(?:virus(?:es)?|viridae|viricota|viricetes|virales|virinae|viroid)(?=$|[^A-Za-z])|"
    r"(?:^|[_\- ])(?:bacteriophage|"
    r"metagenom\w*|"
    r"synthetic[_\- ]?construct|artificial[_\- ]?sequence|expression[_\- ]?vector|"
    r"cloning[_\- ]?vector|plasmid|"
    r"unclassified|unidentified|uncultured|environmental[_\- ]?sample)|"
    # Procaryotes SANS ESPECE NOMMEE. Ajoute le 14/12/2026. Ce ne sont pas des
    # taxons interpretables : `Candidatus` designe un clade candidat jamais mis
    # en culture, et `*_bacterium` / `*_archaeon` est un rang superieur suivi
    # d'un mot generique -- `Chloroflexi_bacterium`, `Euryarchaeota_archaeon`.
    # Ils viennent des metagenomes environnementaux et n'ont ni position ni
    # temps de divergence exploitables. Les bacteries et archees NOMMEES, elles,
    # RESTENT dans la datation : une homologie reelle chez `Clostridium_sp.` ou
    # `Halomonas_hydrothermalis` est un signal, pas un artefact, et c'est au
    # lecteur d'en juger.
    r"(?:^|[_\- ])Candidatus(?=$|[^A-Za-z])|"
    r"_(?:bacterium|archaeon)(?=$|[^A-Za-z])"
    r")",
    re.IGNORECASE,
)


# Sous-ensemble viral : seul cas ou l'exclusion est reportee dans dating.txt
# (capture de gene eucaryote par des virus geants = signal reel). Metagenomes,
# sequences synthetiques et taxons non classes sont ecartes sans mention.
_VIRUS_RE = re.compile(
    r"(?:virus(?:es)?|viridae|viricota|viricetes|virales|virinae|viroid)(?=$|[^A-Za-z])"
    r"|(?:^|[_\- ])bacteriophage",
    re.IGNORECASE,
)


def _is_viral_taxon(name) -> bool:
    return bool(name) and bool(_VIRUS_RE.search(str(name)))


# Taxons procaryotes qui ne designent PAS un genre datable. On ne juge ni sur
# le nom ni sur le domaine seul, mais sur la PROFONDEUR DE LIGNEE, et seulement
# chez les procaryotes.
#
# Ce qu'on ecarte : `Candidatus` n'est pas un genre mais un STATUT de
# nomenclature (ICNP) -- un organisme connu par son seul ADN, jamais cultive,
# ne peut pas recevoir de nom valide. Six organismes sans parente, archees et
# bacteries de phylums differents, se retrouvent donc sous la meme feuille
# `Candidatus`. De meme `Chloroflexi_bacterium` signifie « une bacterie du
# phylum Chloroflexi, non identifiee » : le rang est un phylum, et « bacterium »
# est un mot, pas une espece. Placer un phylum entier sur une seule feuille
# n'a pas de temps de divergence.
#
# Ce qu'on GARDE : toute bacterie ou archee NOMMEE. `Vibrio_parahaemolyticus`,
# `Halomonas_hydrothermalis`, `Rubrobacter_xylanophilus`, `Massilia_sp.` sont
# des isolats cultives, avec une souche type et une position reelle dans
# l'arbre. Si l'exon y est detecte, c'est un signal -- HGT ou faux positif --
# et c'est au lecteur d'en juger, pas au filtre.
#
# POURQUOI RESTREINT AUX PROCARYOTES. `Palpitomonas_bilix`, protiste decrit en
# 2010 et PORTEUR dans un event, a la meme lignee courte
# (`Palpitomonas;Eukaryota;cellular_organisms`) parce qu'OTT ne resout pas ses
# rangs intermediaires. Une regle de profondeur aveugle le supprimerait.
_DOMAINES_PROCARYOTES = ("Bacteria", "Archaea")
_PROFONDEUR_MIN = 3     # nombre de rangs exiges avant `cellular_organisms`


def _domaine_lignee(lignee):
    """Domaine d'un taxon = le rang qui precede `cellular_organisms`.

    `lignee` est la liste ORDONNEE feuille -> racine (cf. _GENUS_LINEAGE).
    """
    toks = [t for t in (lignee or []) if t]
    if "cellular_organisms" not in toks:
        return None, 0
    i = toks.index("cellular_organisms")
    return (toks[i - 1] if i > 0 else None), i


def _procaryote_sans_genre(lignee):
    """True si c'est un procaryote dont la lignee est trop plate pour un genre."""
    dom, profondeur = _domaine_lignee(lignee)
    return dom in _DOMAINES_PROCARYOTES and profondeur < _PROFONDEUR_MIN


def _is_undatable_taxon(name) -> bool:
    """True si ce nom de feuille ne doit pas entrer dans la datation.

    Un nom VIDE en fait partie : la resolution taxonomique a echoue, le taxon
    n'est pas datable, et ETE3 ecrit alors une feuille anonyme qui rend le
    newick illisible a la relecture.
    """
    if name is None or not str(name).strip():
        return True
    return bool(_UNDATABLE_RE.search(str(name)))


def _prune_undatable_leaves(tree, label="", genres_exclus=()):
    """Retire les feuilles non datables et les noeuds internes devenus unaires.

    `genres_exclus` : genres ecartes en plus, decides sur la LIGNEE et non sur
    le nom (cf. _procaryote_sans_genre).

    Retourne la liste des noms retires. L'arbre est modifie en place.
    """
    exclus = set(genres_exclus or ())
    bad = [l for l in tree.get_leaves()
           if _is_undatable_taxon(l.name)
           or (exclus and str(l.name).strip("'\"").split("_")[0] in exclus)]
    if not bad:
        return []
    names = [l.name for l in bad]
    for leaf in bad:
        parent = leaf.up
        leaf.detach()
        # remonte tant que le parent n'a plus qu'un enfant (ou plus aucun)
        while parent is not None and not parent.is_root():
            if len(parent.children) == 0:
                nxt = parent.up
                parent.detach()
                parent = nxt
            elif len(parent.children) == 1:
                nxt = parent.up
                parent.delete(prevent_nondicotomic=False, preserve_branch_length=True)
                parent = nxt
            else:
                break
    print(f"[INFO] {label}dating: {len(names)} undatable leaves removed "
          f"({', '.join(sorted(set(names))[:6])}{'...' if len(set(names)) > 6 else ''})")
    try:
        tree.add_feature("_undatable_removed", names)
    except Exception:
        pass
    return names


def build_dated_tree(tree_nwk: str, ott_to_csv: str, tt_files: dict) -> "Tree":
    """Assign branch lengths in Ma to per-gene tree using TimeTree indexes."""
    sys.setrecursionlimit(100_000)
    ttol_idx, genus_to_ttleaf, genus_to_ttleaves, name_to_ncbi, tt_v5, tt_ttol = _load_timetree_indexes(tt_files)

    # Expose les index pour _date_node_dated (lookup d'âge par nom de clade).
    global _TT_NAME_TO_NCBI, _TT_TTOL_IDX, _GENUS_LINEAGE
    _TT_NAME_TO_NCBI = name_to_ncbi
    _TT_TTOL_IDX = ttol_idx

    # genus → NCBI and genus → OTT lineage (normalised token set) from ott_csv
    genus_to_ncbi = {}
    genus_to_lineage = {}
    if os.path.isfile(ott_to_csv):
        df_ott = pd.read_csv(ott_to_csv, sep="\t", dtype=str)
        for _, row in df_ott.iterrows():
            g = str(row.get("Species", "") or "").strip().split("_")[0]
            n = str(row.get("NCBI", "") or "").strip()
            if g and n and n not in ("", "nan") and g not in genus_to_ncbi:
                genus_to_ncbi[g] = n
            if g and g not in genus_to_lineage:
                lin = [t.strip() for t in str(row.get("taxo_otol", "") or "").split(";") if t.strip()]
                if lin:
                    genus_to_lineage[g] = set(lin)
                    # version ORDONNEE (feuille -> racine) : sert a nommer les noeuds
                    # anonymes par leur dernier ancetre commun.
                    _GENUS_LINEAGE[g] = lin

    tree = Tree(tree_nwk, quoted_node_names=True, format=1)

    # Normalise leaf names to genus
    for leaf in tree.get_leaves():
        leaf.name = leaf.name.strip("'\"").split("_")[0]

    # Élagage NAME-PRESERVING (port de make_DATA_vf_v3.prune_not_in_tt +
    # collapse_singles). ete3 tree.prune() restructure et EFFACE les noms de
    # clades internes (Gnathostomata disparu → racine anonyme) → b* mal placé.
    # Ici : on retire les feuilles hors TimeTree (et les internes ainsi vidés),
    # puis on collapse les nœuds à 1 enfant en gardant l'enfant → les clades
    # internes multi-enfants conservent leur nom.
    tt_genera = set(genus_to_ttleaf.keys()) | {g for g, n in genus_to_ncbi.items() if n in ttol_idx}
    all_leaves = tree.get_leaves()
    keep = [l for l in all_leaves if l.name in tt_genera]
    if 2 <= len(keep) < len(all_leaves):
        keep_set = {l.name for l in keep}
        # retire itérativement toute feuille hors keep (et les internes vidés qui
        # deviennent feuilles à leur tour)
        while True:
            extra = [l for l in tree.get_leaves() if l.name not in keep_set]
            if not extra:
                break
            for l in extra:
                l.detach()
        # collapse des nœuds internes à 1 enfant (garde l'enfant, somme les branches)
        while True:
            singles = [n for n in tree.traverse()
                       if not n.is_root() and not n.is_leaf() and len(n.children) == 1]
            if not singles:
                break
            for n in singles:
                n.delete(prevent_nondicotomic=False, preserve_branch_length=True)
        # racine à 1 enfant → promouvoir l'enfant (clade nommé) comme racine
        while len(tree.children) == 1:
            new_root = tree.children[0]
            new_root.dist += tree.dist
            new_root.detach()
            tree = new_root
        tree.up = None
        tree.dist = 0.0
        print(f"[INFO] dated tree: pruned {len(all_leaves)} -> {len(keep)} datable genera (name-preserving)")
    elif len(keep) < 2:
        print(f"[WARN] only {len(keep)} datable genera — pruning skipped (dating full tree)")

    # ── Datation TTOL — port fidèle de make_DATA_vf_v3.assign_branch_lengths ──
    # Méthode de référence (produit DATA_vf_v3_fixed / les clades du papier) :
    #   nœud interne : 1) nom→NCBI(names.dmp)→TTOL direct ; 2) MRCA des genres
    #     descendants dans TTOL ; 3) MRCA dans TT5 par nom de genre, validé
    #     taxonomiquement (anti-homonymie) + reject sur-agrégation.
    #   feuille : 0.0 ; inconnus : interpolés ; cap 250 Ma sur branches terminales.
    _MAX_TERMINAL_BRANCH = 250.0

    def _ttol_node_age(nd):
        return nd.get_farthest_leaf(topology_only=False)[1]

    def _tt5_leaf_matches_lineage(tt5_leaf, expected_lineage):
        if not expected_lineage:
            return True
        return (tt5_leaf.name or "").strip("'\"").split("_")[0] in expected_lineage

    def _age_of_node(node):
        if node.is_leaf():
            return 0.0
        nm = (node.name or "").strip("'\"")
        # 0. âge canonique du clade (référence TimeTree, _HUMAN_LINEAGE_AGES) :
        #    le plus fiable. Sert d'ancrage à la monotonie et évite les
        #    aberrations des stratégies MRCA (ex. Eumetazoa 2683 Ma).
        if nm in _HUMAN_LINEAGE_AGES:
            return float(_HUMAN_LINEAGE_AGES[nm])
        # 1. nom de clade -> NCBI (names.dmp) -> TTOL Internal Labelled (direct)
        ncbi_id = name_to_ncbi.get(nm)
        if ncbi_id and ncbi_id in ttol_idx:
            return _ttol_node_age(ttol_idx[ncbi_id])
        # 2. MRCA des genres descendants dans TTOL
        leaf_genera = [l.name for l in node.get_leaves()]
        ttol_tips = []
        for g in leaf_genera:
            gid = genus_to_ncbi.get(g)
            if gid and gid in ttol_idx:
                gnode = ttol_idx[gid]
                ttol_tips.append(gnode.get_leaves()[0] if not gnode.is_leaf() else gnode)
        if len(ttol_tips) >= 2:
            try:
                return _ttol_node_age(tt_ttol.get_common_ancestor(ttol_tips))
            except Exception:
                pass
        # 3. MRCA dans TT5. Résolution des homonymes par ANCRAGE : les genres à
        #    occurrence UNIQUE dans TT5 servent d'ancres (position sans ambiguïté) ;
        #    pour chaque genre homonyme (plusieurs occurrences, ex. Calamus poisson
        #    vs palmier) on retient l'occurrence topologiquement la plus proche du
        #    clade défini par les ancres.
        anchors = []                       # feuilles des genres à occurrence unique
        homonyms = []                      # listes d'occurrences des genres homonymes
        for g in leaf_genera:
            occs = genus_to_ttleaves.get(g)
            if not occs:
                continue
            if len(occs) == 1:
                if _tt5_leaf_matches_lineage(occs[0], genus_to_lineage.get(g)):
                    anchors.append(occs[0])
            else:
                homonyms.append(occs)
        tt5_leaves = list(anchors)
        if homonyms:
            anchor_node = None
            if len(anchors) >= 2:
                try:
                    anchor_node = tt_v5.get_common_ancestor(anchors)
                except Exception:
                    anchor_node = None
            elif len(anchors) == 1:
                anchor_node = anchors[0]
            for occs in homonyms:
                if anchor_node is None:
                    tt5_leaves.append(occs[0])        # aucune ancre : best effort
                else:
                    def _tdist(l, _a=anchor_node):
                        try:
                            return tt_v5.get_distance(l, _a, topology_only=True)
                        except Exception:
                            return float("inf")
                    tt5_leaves.append(min(occs, key=_tdist))
        if len(tt5_leaves) >= 2:
            try:
                mrca = tt_v5.get_common_ancestor(tt5_leaves)
                age = mrca.get_farthest_leaf(topology_only=False)[1]
                if age > 1000.0 and len(mrca.get_leaves()) > 10000:
                    return None
                return age
            except Exception:
                pass
        return None

    node_age = {}
    for node in tree.traverse("postorder"):
        node_age[id(node)] = _age_of_node(node)

    root = tree.get_tree_root()
    if node_age[id(root)] is None:
        node_age[id(root)] = tt_v5.get_farthest_leaf(topology_only=False)[1]

    # interpolation des ages inconnus (preordre)
    for node in tree.traverse("preorder"):
        if node_age[id(node)] is not None:
            continue
        parent_age = node_age.get(id(node.up), 0.0) or 0.0
        child_ages = [node_age[id(c)] for c in node.children if node_age.get(id(c)) is not None]
        node_age[id(node)] = (parent_age + max(child_ages)) / 2.0 if child_ages else parent_age * 0.75

    # --- Rendre l'arbre ULTRAMÉTRIQUE (correctif "newick honnête") ---
    # Les âges sont cherchés indépendamment par nœud, donc NON monotones : un
    # descendant peut ressortir plus vieux que son ancêtre (ex. Eumetazoa 2683
    # sous Metazoa). On corrige AVANT de calculer les branches :
    #   1) monotonie (down-cap en preorder) : un nœud ne peut pas être plus
    #      vieux que son parent -> les aberrations profondes sont capées sur
    #      l'ancêtre sain (ancré par l'âge canonique quand il existe) ;
    #   2) feuilles = 0 (le présent) -> l'arbre devient réellement ultramétrique.
    #
    # SHIRE_DATING_NO_MONOTONIC=1 desactive la contrainte de monotonie (les
    # feuilles restent mises a 0). Uniquement destine aux tests de robustesse de
    # l'heuristique de datation ; sans effet par defaut.
    _no_mono = os.environ.get("SHIRE_DATING_NO_MONOTONIC", "0") == "1"
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        parent_age = node_age.get(id(node.up), 0.0) or 0.0
        my_age = node_age.get(id(node), 0.0) or 0.0
        if node.is_leaf():
            node_age[id(node)] = 0.0
        else:
            node_age[id(node)] = my_age if _no_mono else min(my_age, parent_age)

    # longueurs de branches (Ma) = age(parent) - age(nœud) >= 0.
    # Plus de plancher 0.5 ni de cap 250 Ma : ces bidouilles ne servaient qu'à
    # masquer le non-monotone et gonflaient get_farthest_leaf (Bilateria 825,
    # Eumetazoa 2683...). L'arbre est maintenant ultramétrique par construction.
    for node in tree.traverse():
        if node.is_root():
            node.dist = 0.0
            continue
        parent_age = node_age.get(id(node.up), 0.0) or 0.0
        my_age = node_age.get(id(node), 0.0) or 0.0
        node.dist = max(0.0, parent_age - my_age)

    print("[INFO] dated via TTOL (make_DATA_vf_v3 method)")

    # Cap tree depth at LUCA. Non-monotone TTOL age assignments can inflate the
    # deepest root->tip path well beyond any real age (seen: 7510 Ma on
    # pan-cellular MEX trees). If the deepest path exceeds LUCA (cellular
    # organisms ~4250 Ma), rescale all branch lengths proportionally so the tree
    # tops out at LUCA. Shallow trees (e.g. cassette) stay below the ceiling and
    # are left untouched.
    # SHIRE_DATING_NO_CAP=1 desactive le plafond LUCA (tests de robustesse).
    _LUCA_MAX = _HUMAN_LINEAGE_AGES.get("cellular_organisms", 4250.0)
    if os.environ.get("SHIRE_DATING_NO_CAP", "0") == "1":
        _LUCA_MAX = float("inf")
    try:
        _far_leaf, max_depth = tree.get_farthest_leaf(topology_only=False)
        if max_depth and max_depth > _LUCA_MAX:
            scale = _LUCA_MAX / max_depth
            for node in tree.traverse():
                node.dist *= scale
            print(f"[INFO] dated tree depth {max_depth:.1f} Ma > {_LUCA_MAX} Ma "
                  f"→ rescaled x{scale:.4f} to cap at LUCA")
    except Exception as e:
        print(f"[WARN] LUCA depth cap failed: {e}")

    # Virus / metagenomes / sequences synthetiques : hors datation (cf.
    # _UNDATABLE_RE). Couvre Hard Dollo, Hard Dollo MEX et PastML, qui
    # travaillent tous sur cet arbre.
    #
    # S'y ajoutent les procaryotes dont la lignee ne descend pas jusqu'au genre
    # (cf. _procaryote_sans_genre) : `Candidatus`, `Chloroflexi`, `Firmicutes`
    # employes comme feuilles. Les bacteries et archees NOMMEES restent.
    _plats = {g for g, lin in _GENUS_LINEAGE.items()
              if _procaryote_sans_genre(lin)}
    _prune_undatable_leaves(tree, label="build_dated_tree ",
                            genres_exclus=_plats)

    return tree


def _query_anchor_genus(output_folder):
    """Genre de la SEQUENCE REQUETE, le seul que b* ne peut pas exclure.

    L'evenement est DEFINI sur la sequence requete : elle ne peut pas etre un faux
    positif, et le modele ne doit pas avoir le droit de l'ecarter via le taux d'erreur
    aux feuilles. Sans cette contrainte, Hard Dollo place parfois l'origine dans un
    clade qui EXCLUT la requete, ce qui est impossible par construction (vu sur 5
    evenements ColabFold a faible densite de porteurs : 0,7 a 10 % des genres).

    Le genre est deduit du prefixe de l'identifiant de gene present dans le chemin de
    sortie : ENSG0... = Ensembl humain -> Homo. Les autres prefixes ne sont pas mappes
    et l'ancrage est alors desactive (avec un avertissement), plutot que de deviner.

    Renvoie un set d'au plus un genre.
    """
    m = re.search(r"(ENS[A-Z]*G\d+)", str(output_folder))
    if not m:
        return set()
    gid = m.group(1)
    if gid.startswith("ENSG0"):
        return {"Homo"}
    print(f"[WARN] genre de la requete inconnu pour {gid} : datation sans ancrage")
    return set()


def reconstruct_hard_dollo(dated_tree, output_tsv_path: str, output_folder: str,
                            date_output: str, ott_to_csv: str, omic: bool = False,
                            anchor_genera=None):
    """Hard Dollo ML reconstruction (Alekseyenko 2008) on a dated tree."""
    import scipy.optimize

    EPS = 0.05  # P(observe CAN | true ALT) — false positive rate

    df = pd.read_csv(output_tsv_path, sep="\t", dtype=str)
    # En OMIC (--msa-input-path), les feuilles de l'arbre daté sont au GENRE
    # (build_dated_tree normalise pour matcher TimeTree) alors que la colonne
    # "Species" de la CSV peut être "Genus_species" (entrées Ensembl). On agrège
    # alors la présence au genre (CAN/BOTH prioritaire) pour ne pas perdre un CAN
    # porté par une entrée espèce (ex. Ornithorhynchus_anatinus -> Ornithorhynchus).
    # Hors OMIC : comportement historique inchangé (match par nom exact).
    # Agregation au GENRE, inconditionnelle : build_dated_tree normalise TOUJOURS
    # les feuilles au genre pour matcher TimeTree, quel que soit --omic. Conditionner
    # l'agregation sur --omic (transmis seulement avec --msa-input-path, cf.
    # Shire_main.nf) laissait les etats indexes a l'espece face a des feuilles au
    # genre : aucune correspondance, tout retombait sur ALT et la datation
    # s'effondrait (vu sur les MSA ColabFold : 6 genres presents au lieu de 250).
    # Meme choix que reconstruct_hard_dollo_mex, qui agrege deja sans condition.
    species_presence = {}
    for sp, grp in df.groupby("Species"):
        genus = str(sp).split("_")[0]
        is_can = ("CAN" in set(grp["Presence"])) or ("BOTH" in set(grp["Presence"]))
        if is_can:
            species_presence[genus] = "CAN"
        else:
            species_presence.setdefault(genus, "ALT")

    _key = lambda n: str(n).split("_")[0]
    for leaf in dated_tree.get_leaves():
        leaf.add_feature("_obs", species_presence.get(_key(leaf.name), "ALT"))

    # --- Felsenstein bottom-up (log-space, irreversible model) ---
    def _felsenstein(q_loss):
        log_lk = {}
        for node in dated_tree.traverse("postorder"):
            if node.is_leaf():
                obs = node._obs
                log_lk[id(node)] = [
                    np.log(1 - EPS) if obs == "ALT" else np.log(EPS),
                    np.log(EPS)     if obs == "ALT" else np.log(1 - EPS),
                ]
            else:
                lk = [0.0, 0.0]
                for child in node.children:
                    t = max(child.dist, 0.1)
                    p_stay = np.exp(-q_loss * t)
                    # state 0 = ALT, state 1 = CAN
                    # P[parent=ALT → child=ALT] = 1, P[parent=ALT → child=CAN] = 0
                    # P[parent=CAN → child=ALT] = 1-e^(-qt), P[parent=CAN → child=CAN] = e^(-qt)
                    child_lk = log_lk[id(child)]
                    lk[0] += child_lk[0]  # ALT parent: child must be ALT
                    lk[1] += np.logaddexp(
                        np.log(p_stay)       + child_lk[1],
                        np.log(1 - p_stay)   + child_lk[0],
                    )
                log_lk[id(node)] = lk
        return log_lk

    # ML estimate of q_loss
    root = dated_tree.get_tree_root()

    def neg_logL(log_q):
        q = np.exp(log_q)
        lk = _felsenstein(q)
        return -lk[id(root)][1]  # gain assumed at root for optimisation

    result = scipy.optimize.minimize_scalar(neg_logL, bounds=(-10, np.log(20)), method="bounded")
    q_loss = np.exp(result.x)
    log_lk = _felsenstein(q_loss)

    # Outside sums: P(all leaves OUTSIDE subtree | ALT, ε)
    def _outside_alt(node):
        # Utilise l'etat deja normalise par genre (_obs) au lieu d'un lookup par nom brut.
        outside = set(dated_tree.get_leaves()) - set(node.get_leaves())
        return sum(np.log(1 - EPS) if l._obs == "ALT" else np.log(EPS) for l in outside)

    # Genres ancres : attestes par la SEED, donc non rejetables comme faux positifs.
    # b* doit les contenir tous -> l'origine ne peut pas exclure la sequence requete.
    anchors = set(anchor_genera or ())
    if anchors:
        # La requete doit etre PORTEUSE : si son genre est absent de l'arbre ou n'y
        # porte pas l'exon, il n'y a aucun porteur credible et l'evenement n'est pas
        # datable. Produire une origine dans ce cas donne un clade arbitraire (vu :
        # Rhabditida, Lepidosauria sur zero porteur).
        carriers = {str(l.name).split("_")[0] for l in dated_tree.get_leaves()
                    if species_presence.get(_key(l.name), "ALT") == "CAN"}
        missing = anchors - carriers
        if missing:
            print(f"[WARN] la requete ({', '.join(sorted(missing))}) ne porte pas l'exon "
                  f"apres filtrage : evenement non datable, pas de date.txt")
            write_failure(os.path.dirname(os.path.normpath(output_folder)), "dates", "QUERY_NOT_CARRIER",
                          f"{', '.join(sorted(missing))} is not among the {len(carriers)} carrier genera after filtering")
            return None
        print(f"[INFO] hard_dollo: b* contraint a contenir {', '.join(sorted(anchors))}")

    def _covers_anchors(node):
        if not anchors:
            return True
        return anchors <= {str(l.name).split("_")[0] for l in node.get_leaves()}

    # Find b* (gain branch)
    best_logL = -np.inf
    b_star = None
    for node in dated_tree.traverse("preorder"):
        if not _covers_anchors(node):
            continue
        # racine incluse comme candidat b* (comme hard_dollo_ml de V4_all) :
        # 8/13 gènes ont le gain à la racine ; l'exclure force un cran trop récent.
        score = log_lk[id(node)][1] + _outside_alt(node)
        if score > best_logL:
            best_logL = score
            b_star = node

    # Marginal reconstruction conditional on b*
    b_star_leaves = set(l.name for l in b_star.get_leaves()) if b_star else set()
    for node in dated_tree.traverse():
        if node.is_leaf():
            obs = species_presence.get(node.name, "ALT")
            node.add_feature("Presence", obs)
        elif b_star and node in list(b_star.traverse()):
            node.add_feature("Presence", "CAN")
        else:
            node.add_feature("Presence", "ALT")

    # Save tree
    pastml_dir = os.path.join(output_folder, "final_tree_pastml")
    os.makedirs(pastml_dir, exist_ok=True)
    tree_out = os.path.join(pastml_dir, "named.tree_final_tree.nwk")
    dated_tree.write(outfile=tree_out, format=1, features=["Presence"])
    print(f"[OK] Hard Dollo tree written to {tree_out}")

    # Date emergence node — branche-based depth (arbre déjà daté en MYA)
    clade_root, age_root = _date_node_dated(root)

    clade_emerg, age_emerg = "Unknown", "Unknown"
    emergence_name = None
    if b_star is not None:
        emergence_name = b_star.name or None
        clade_emerg, age_emerg = _date_node_dated(b_star)

    # Virus ecartes de la phylogenie mais PORTEURS de l'exon : signal reel de
    # capture de gene par des virus geants, on le reporte. Les autres taxons non
    # datables (metagenomes, constructions synthetiques) sont tus.
    viral_present = sorted({
        n for n in getattr(dated_tree, "_undatable_removed", [])
        if _is_viral_taxon(n) and species_presence.get(_key(n), "ALT") == "CAN"
    })

    with open(date_output, "w", encoding="utf-8") as f:
        f.write(f"Ancestral state: Absence\n")
        f.write(f"Clade ancestral: {clade_root}\n")
        f.write(f"Date ancestral: {age_root} MYA\n")
        if b_star is not None:
            f.write(f"\nClade emergence: {clade_emerg}\n")
            f.write(f"Date emergence: {age_emerg} MYA\n")
        if viral_present:
            f.write(f"\nAlso detected in viruses (excluded from dating): "
                    f"{', '.join(viral_present)}\n")

    return emergence_name


def _hard_dollo_fit(dated_tree, present_keys, key_fn, EPS=0.05):
    """Fit one single-origin (Dollo) binary character on a dated tree.

    A leaf is in state 1 (exon present) iff key_fn(leaf.name) is in
    present_keys, else state 0 (absent). Same irreversible Felsenstein
    machinery as reconstruct_hard_dollo (loss rate q_loss estimated by ML).

    Returns (b_star, best_logL) where b_star is the ML single-origin node.
    """
    import scipy.optimize

    for leaf in dated_tree.get_leaves():
        leaf.add_feature("_present", 1 if key_fn(leaf.name) in present_keys else 0)

    def _felsenstein(q_loss):
        log_lk = {}
        for node in dated_tree.traverse("postorder"):
            if node.is_leaf():
                p = node._present
                log_lk[id(node)] = [
                    np.log(1 - EPS) if p == 0 else np.log(EPS),      # state 0 = absent
                    np.log(EPS)     if p == 0 else np.log(1 - EPS),  # state 1 = present
                ]
            else:
                lk = [0.0, 0.0]
                for child in node.children:
                    t = max(child.dist, 0.1)
                    p_stay = np.exp(-q_loss * t)
                    clk = log_lk[id(child)]
                    lk[0] += clk[0]  # absent parent: child must stay absent
                    lk[1] += np.logaddexp(
                        np.log(p_stay)     + clk[1],
                        np.log(1 - p_stay) + clk[0],
                    )
                log_lk[id(node)] = lk
        return log_lk

    root = dated_tree.get_tree_root()

    def neg_logL(log_q):
        lk = _felsenstein(np.exp(log_q))
        return -lk[id(root)][1]

    res = scipy.optimize.minimize_scalar(neg_logL, bounds=(-10, np.log(20)), method="bounded")
    log_lk = _felsenstein(np.exp(res.x))

    def _outside_absent(node):
        outside = set(dated_tree.get_leaves()) - set(node.get_leaves())
        return sum(np.log(1 - EPS) if l._present == 0 else np.log(EPS) for l in outside)

    best_logL, b_star = -np.inf, None
    for node in dated_tree.traverse("preorder"):
        score = log_lk[id(node)][1] + _outside_absent(node)
        if score > best_logL:
            best_logL, b_star = score, node
    return b_star, best_logL


def _age_num(node):
    """Numeric age (Ma) of a dated node, or -1.0 if not datable."""
    _, age = _date_node_dated(node)
    try:
        return float(age)
    except (TypeError, ValueError):
        return -1.0


def reconstruct_hard_dollo_mex(dated_tree, output_tsv_path, output_folder,
                               date_output, ott_to_csv, omic=False):
    """Hard Dollo reconstruction for mutually exclusive exons.

    Biological model: the two exons arise once, together, from an ancestral
    tandem duplication (root = BOTH). No exon is gained inside the tree; each
    exon can only be lost, irreversibly (Dollo). We fit each exon as a single
    origin character, infer which one is ancestral (the older single-origin
    node b*) and date the appearance of the derived (younger) exon.

    Presence is aggregated to genus unconditionally, because the dated tree
    tips are always genus-level (build_dated_tree), independently of --omic
    (MEX typically runs in ColabFold mode, without --omic).

    date.txt (English): root clade/age (BOTH ancestor), which exon is oldest,
    and the derived exon's emergence clade/age. Returns the emergence node
    name (derived exon's b*) for the star marker, or None.
    """
    df = pd.read_csv(output_tsv_path, sep="\t", dtype=str)

    # Virus (surtout NCLDV/virus géants) : ils portent parfois un homologue de
    # l'exon, mais par TRANSFERT HORIZONTAL (HGT), pas par descendance verticale.
    # Ils n'ont pas de position/temps de divergence dans l'arbre cellulaire ->
    # on les EXCLUT du dating (sinon ils fabriqueraient une fausse origine LUCA),
    # mais on garde l'info "présent aussi chez virus" par forme (CAN/ALT) pour
    # date.txt (signal réel : capture de gène eucaryote par des virus géants).
    _VIRUS_RE = re.compile(r"virus|viricota|viridae", re.IGNORECASE)

    # A genus carries CAN if any of its rows is CAN/BOTH, ALT if any is ALT/BOTH.
    can_present, alt_present = set(), set()
    viral_can, viral_alt = set(), set()
    for sp, grp in df.groupby("Species"):
        states = set(grp["Presence"])
        has_c = "CAN" in states or "BOTH" in states
        has_a = "ALT" in states or "BOTH" in states
        if _VIRUS_RE.search(str(sp)):
            if has_c:
                viral_can.add(str(sp))
            if has_a:
                viral_alt.add(str(sp))
            continue  # virus -> hors dating (HGT, non daté)
        genus = str(sp).split("_")[0]
        if has_c:
            can_present.add(genus)
        if has_a:
            alt_present.add(genus)

    key_fn = lambda n: str(n).strip("'\"").split("_")[0]

    b_can = b_alt = None
    if can_present:
        b_can, _ = _hard_dollo_fit(dated_tree, can_present, key_fn)
    if alt_present:
        b_alt, _ = _hard_dollo_fit(dated_tree, alt_present, key_fn)

    # Annotate: an internal node carries an exon iff it lies in that exon's
    # single-origin subtree; leaves use their observed genus-level state.
    can_nodes = set(b_can.traverse()) if b_can is not None else set()
    alt_nodes = set(b_alt.traverse()) if b_alt is not None else set()
    for node in dated_tree.traverse():
        if node.is_leaf():
            k = key_fn(node.name)
            has_c, has_a = k in can_present, k in alt_present
        else:
            has_c, has_a = node in can_nodes, node in alt_nodes
        node.add_feature("Presence", "BOTH" if (has_c and has_a)
                         else "CAN" if has_c else "ALT" if has_a else "ALT")

    root = dated_tree.get_tree_root()
    clade_root, age_root = _date_node_dated(root)

    # Ancestral exon = the one with the older (deeper) single-origin node;
    # the other is the derived exon whose appearance we date at its b*.
    oldest = derived = b_derived = None
    if b_can is not None and b_alt is not None:
        if _age_num(b_can) >= _age_num(b_alt):
            oldest, derived, b_derived = "CAN", "ALT", b_alt
        else:
            oldest, derived, b_derived = "ALT", "CAN", b_can
    elif b_can is not None:
        oldest = "CAN"   # only CAN observed → single conserved form
    elif b_alt is not None:
        oldest = "ALT"

    emergence_name = None
    clade_der, age_der = "Unknown", "Unknown"
    if b_derived is not None:
        emergence_name = b_derived.name or None
        clade_der, age_der = _date_node_dated(b_derived)

    # Save annotated tree (same path as the other methods)
    pastml_dir = os.path.join(output_folder, "final_tree_pastml")
    os.makedirs(pastml_dir, exist_ok=True)
    tree_out = os.path.join(pastml_dir, "named.tree_final_tree.nwk")
    dated_tree.write(outfile=tree_out, format=1, features=["Presence"])
    print(f"[OK] Hard Dollo (MEX) tree written to {tree_out}")

    with open(date_output, "w", encoding="utf-8") as f:
        f.write("Ancestral state: BOTH\n")
        f.write(f"Root clade: {clade_root}\n")
        f.write(f"Root age: {age_root} MYA\n")
        f.write("\n")
        f.write(f"Oldest exon: {oldest or 'Unknown'}\n")
        if derived is not None:
            f.write(f"Derived exon: {derived}\n")
            f.write(f"Emergence clade: {clade_der}\n")
            f.write(f"Emergence age: {age_der} MYA\n")
        else:
            f.write("Derived exon: none (single form observed)\n")
        # Homologues viraux (hors dating, HGT) — par forme d'exon
        f.write("\n")
        f.write(f"Viral homologs (CAN): {', '.join(sorted(viral_can)) if viral_can else 'none'}\n")
        f.write(f"Viral homologs (ALT): {', '.join(sorted(viral_alt)) if viral_alt else 'none'}\n")

    return emergence_name


def reconstruct_pastml(dated_tree, output_tsv_path: str, output_folder: str,
                        date_output: str, ott_to_csv: str, event_type: str,
                        omic: bool = False):
    """PastML MPPA F81 reconstruction on a dated tree."""
    import subprocess as _sub

    pastml_dir = os.path.join(output_folder, "pastML")
    os.makedirs(pastml_dir, exist_ok=True)

    # Write plain newick (no NHX) for PastML
    input_nwk = os.path.join(pastml_dir, "input_tree.nwk")
    # format=3 (all branches + all names) : conserve les noms de clades internes
    # (Gnathostomata, Chordata, ...) pour que PastML les utilise comme IDs dans
    # combined_ancestral_states.tsv → annotation Presence correctement transférée
    # aux nœuds internes du dated_tree en mémoire.
    dated_tree.write(outfile=input_nwk, format=3)

    # Build annotation from TSV
    df = pd.read_csv(output_tsv_path, sep="\t", dtype=str)
    annotation_path = os.path.join(pastml_dir, "annotation.tsv")
    # OMIC : tips au genre (build_dated_tree) mais "Species" parfois "Genus_species".
    # On agrège l'annotation au genre (Presence prioritaire). Hors OMIC : inchangé.
    # Agregation au GENRE, inconditionnelle : meme raison que dans
    # reconstruct_hard_dollo (les feuilles de l'arbre date sont toujours au genre).
    genus_state = {}
    for sp, grp in df.groupby("Species"):
        genus = str(sp).split("_")[0]
        is_pres = ("CAN" in set(grp["Presence"])) or ("BOTH" in set(grp["Presence"]))
        if is_pres:
            genus_state[genus] = "Presence"
        else:
            genus_state.setdefault(genus, "Absence")
    rows = [{"ID": g, "state": st} for g, st in genus_state.items()]
    pd.DataFrame(rows).to_csv(annotation_path, sep="\t", index=False)

    # Run PastML
    cmd = [
        "pastml",
        "--tree", input_nwk,
        "--data", annotation_path,
        "--columns", "state",
        "--prediction_method", "MPPA",
        "--model", "F81",
        "--work_dir", pastml_dir,
        "--html_compressed", os.path.join(pastml_dir, "summary_compressed.html"),
        "--recursion_limit", "50000",
    ]
    print("[INFO] Running PastML:", " ".join(cmd))
    _sub.run(cmd, check=True)

    # Read PastML output → annotate tree
    states_file = next(
        (os.path.join(pastml_dir, f) for f in os.listdir(pastml_dir)
         if f.startswith("combined_ancestral_states")),
        None
    )
    node_states = {}
    if states_file:
        df_states = pd.read_csv(states_file, sep="\t", dtype=str)
        for _, row in df_states.iterrows():
            nid = str(row.iloc[0])
            raw = str(row.get("state", "") or row.iloc[1] if len(row) > 1 else "")
            parts = [s.strip() for s in raw.split(",")]
            if "Presence" in parts and "Absence" in parts:
                node_states[nid] = "BOTH"
            elif "Presence" in parts:
                node_states[nid] = "CAN"
            else:
                node_states[nid] = "ALT"

    # La racine est SANS NOM dans le newick envoye a PastML ; PastML la designe
    # par l'ID litteral "root" dans combined_ancestral_states. Sans ce repli, son
    # etat n'etait jamais relu et elle retombait sur "ALT" par defaut.
    for node in dated_tree.traverse():
        key = node.name or ""
        if node.is_root() and "root" in node_states:
            key = "root"
        node.add_feature("Presence", node_states.get(key, "ALT"))

    # Find emergence node: highest CAN node whose parent is ALT, with most CAN descendants.
    # La RACINE est incluse comme candidat, comme dans reconstruct_hard_dollo : si
    # PastML la reconstruit en Presence, le gain est a la racine (ou au-dessus).
    # L'exclure forcait systematiquement un cran trop recent et rendait la
    # comparaison avec Hard Dollo non comparable sur ces evenements.
    root = dated_tree.get_tree_root()
    candidate = None
    best_can_count = -1
    if getattr(root, "Presence", "ALT") in ("CAN", "BOTH"):
        candidate = root
        best_can_count = sum(
            1 for l in root.get_leaves()
            if getattr(l, "Presence", "ALT") in ("CAN", "BOTH")
        )
    for node in dated_tree.traverse("preorder"):
        if node.is_root():
            continue
        if getattr(node, "Presence", "ALT") in ("CAN", "BOTH") and \
                getattr(node.up, "Presence", "ALT") == "ALT":
            can_count = sum(
                1 for l in node.get_leaves()
                if getattr(l, "Presence", "ALT") in ("CAN", "BOTH")
            )
            if can_count > best_can_count:
                best_can_count = can_count
                candidate = node

    # Save annotated tree
    pastml_out_dir = os.path.join(output_folder, "final_tree_pastml")
    os.makedirs(pastml_out_dir, exist_ok=True)
    tree_out = os.path.join(pastml_out_dir, "named.tree_final_tree.nwk")
    dated_tree.write(outfile=tree_out, format=1, features=["Presence"])

    # Copy PastML dir into output_folder
    pastml_final = os.path.join(output_folder, "pastML")
    if pastml_final != pastml_dir:
        import shutil
        shutil.copytree(pastml_dir, pastml_final, dirs_exist_ok=True)

    # Date — branche-based depth (arbre déjà daté en MYA)
    clade_root, age_root = _date_node_dated(root)

    clade_emerg, age_emerg = "Unknown", "Unknown"
    emergence_name = None
    if candidate is not None:
        emergence_name = candidate.name or None
        clade_emerg, age_emerg = _date_node_dated(candidate)

    # Meme convention de sortie que reconstruct_hard_dollo : le clade d'emergence
    # est ecrit meme quand le gain est a la racine (il vaut alors le clade
    # ancestral), sans quoi les deux methodes ne sont pas comparables.
    ancestral = "Absence" if candidate is not None and candidate is not root else "Presence"
    with open(date_output, "w", encoding="utf-8") as f:
        f.write(f"Ancestral state: {ancestral}\n")
        f.write(f"Clade ancestral: {clade_root}\n")
        f.write(f"Date ancestral: {age_root} MYA\n")
        if candidate is not None:
            f.write(f"\nClade emergence: {clade_emerg}\n")
            f.write(f"Date emergence: {age_emerg} MYA\n")

    return emergence_name


def reconstruct_sankoff_cassette(final_nwk, output_tsv_path, output_folder, date_output, ott_to_csv):
    """
    Reconstruction Sankoff pour cassette exon (skipped exon).
    États : CAN (exon présent) / ALT (exon absent). BOTH traité comme CAN en interne.
    Matrice de coûts asymétrique : cost_gain = n_feuilles, cost_loss = 1.
    Rend les gains extrêmement coûteux (Dollo-like) sans les interdire formellement.
    """
    INF = float('inf')
    STATES = ["CAN", "ALT"]

    tree = Tree(final_nwk, format=1)
    # Sankoff n'utilise pas build_dated_tree : filtrage explicite ici.
    _prune_undatable_leaves(tree, label="sankoff ")
    df = pd.read_csv(output_tsv_path, sep='\t', dtype=str)

    # Mapping species → état original (CAN/ALT/BOTH) et état DP (CAN ou ALT)
    leaf_original = {}
    leaf_dp = {}
    for species, group in df.groupby("Species"):
        presences = set(group["Presence"])
        if "BOTH" in presences:
            leaf_original[species] = "BOTH"
            leaf_dp[species] = "CAN"
        elif "CAN" in presences:
            leaf_original[species] = "CAN"
            leaf_dp[species] = "CAN"
        else:
            leaf_original[species] = "ALT"
            leaf_dp[species] = "ALT"

    cost_gain = 10_000  # ALT → CAN : gain unique, très pénalisé (Dollo-like)
    cost_loss = 1       # CAN → ALT : pertes multiples autorisées

    w = {
        ("CAN", "CAN"): 0,
        ("CAN", "ALT"): cost_loss,
        ("ALT", "CAN"): cost_gain,
        ("ALT", "ALT"): 0,
    }

    # Passe 1 — bottom-up (postorder)
    dp = {}
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            s = leaf_dp.get(node.name, "ALT")
            dp[id(node)] = {"CAN": 0 if s == "CAN" else INF,
                            "ALT": 0 if s == "ALT" else INF}
        else:
            costs = {}
            for s in STATES:
                total = 0.0
                for child in node.children:
                    best = min(w[(s, t)] + dp[id(child)][t] for t in STATES)
                    total += best
                costs[s] = total
            dp[id(node)] = costs

    # Passe 2 — top-down (preorder)
    root = tree.get_tree_root()
    root.add_feature("Presence", "ALT")  # Dollo prior : caractère absent à la root

    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        parent_state = node.up.Presence
        if node.is_leaf():
            node.add_feature("Presence", leaf_original.get(node.name, "ALT"))
        else:
            best = min(STATES, key=lambda s: w[(parent_state, s)] + dp[id(node)][s])
            node.add_feature("Presence", best)

    # Nœud d'émergence = première transition ALT→CAN dans l'arbre Sankoff (Dollo : unique)
    emergence_node = None
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        if getattr(node, "Presence", "ALT") in ("CAN", "BOTH") and getattr(node.up, "Presence", "ALT") == "ALT":
            emergence_node = node
            break

    # Datation sur les objets ETE3 vivants
    try:
        clade_root, age_root = _date_node(root, ott_to_csv)
    except Exception as e:
        clade_root, age_root = root.name or "unnamed_clade", f"Unknown ({e})"

    clade_emerg, age_emerg = "Unknown", "Unknown"
    if emergence_node is not None:
        try:
            clade_emerg, age_emerg = _date_node(emergence_node, ott_to_csv)
        except Exception as e:
            clade_emerg = emergence_node.name or "Unknown"
            age_emerg = f"Unknown ({e})"

    pastml_dir = os.path.join(output_folder, "final_tree_pastml")
    os.makedirs(pastml_dir, exist_ok=True)
    tree_out = os.path.join(pastml_dir, "named.tree_final_tree.nwk")
    tree.write(outfile=tree_out, format=1, features=["Presence"])

    # Ancestral state : Presence si CAN depuis la root (exon conservé), Absence sinon
    # clade_root == clade_emerg : root unnamed dont le fallback donne le même clade que l'émergence
    if emergence_node is None or emergence_node is root or clade_root == clade_emerg:
        ancestral_state_label = "Presence"
        # Exon conservé : pas de transition ALT→CAN identifiable.
        # On écrit quand même Clade/Date emergence = root pour qu'il y ait toujours
        # une datation exploitable downstream (CSV de comparaison, plots).
        clade_emerg_out, age_emerg_out = clade_root, age_root
    else:
        ancestral_state_label = "Absence"
        clade_emerg_out, age_emerg_out = clade_emerg, age_emerg

    with open(date_output, "w", encoding="utf-8") as f:
        f.write(f"Ancestral state: {ancestral_state_label}\n")
        f.write(f"Clade ancestral: {clade_root}\n")
        f.write(f"Date ancestral: {age_root} MYA\n")
        f.write("\n")
        f.write(f"Clade emergence: {clade_emerg_out}\n")
        f.write(f"Date emergence: {age_emerg_out} MYA\n")

    return emergence_node.name if emergence_node is not None else None


def main():
    parser = argparse.ArgumentParser(
        description="Script pour dater à partir de deux fichiers MSA et d'un fichier s_exon."
    )
    parser.add_argument("output_folder", help="Répertoire de sortie")
    parser.add_argument("msa_alt_file", help="Fichier MSA ALT")
    parser.add_argument("msa_can_file", help="Fichier MSA CAN")
    parser.add_argument("s_exon_file", help="Fichier s_exon (table thoraxe)")
    parser.add_argument("--event_type", choices=["cassette", "mut_exclusive"], required=True,
                        help="Type d'événement d'épissage : cassette ou mut_exclusive")
    parser.add_argument("--timetree_dir", default=None,
                        help="Dossier TimeTree (Time_tree/*.nwk + ncbi_taxonomy/{names,nodes,merged}.dmp)")
    parser.add_argument("--ott_dir", default=None,
                        help="Dossier d'une release de taxonomie Open Tree "
                             "(taxonomy.tsv + synonyms.tsv). Defaut : $SHIRE_OTT_DIR.")
    parser.add_argument("--reconstruction_method", default=None,
                        choices=["sankoff", "hard_dollo", "pastml", "fitch"],
                        help="Méthode de reconstruction (défaut : hard_dollo en cassette, sankoff si les "
                             "arbres TimeTree manquent ; fitch en mut_exclusive)")
    parser.add_argument("--omic", action="store_true",
                        help="Mode OMIC (--msa-input-path) : agrège la présence au genre "
                             "pour matcher les tips genre produits par build_dated_tree.")
    parser.add_argument("--render-full-tree", dest="render_full_tree", action="store_true",
                        help="Produit l'ancienne image circulaire ETE3 complète "
                             "(annotated_tree.png/svg). OFF par défaut (trop lourde) ; la "
                             "représentation simplifiée est générée en aval (make_simple_trees).")
    args = parser.parse_args()

    output_folder = args.output_folder
    msa_alt_file = args.msa_alt_file
    msa_can_file = args.msa_can_file
    s_exon_file = args.s_exon_file
    is_cassette = args.event_type == "cassette"
    ott_to_csv = os.path.join(output_folder, "species_to_ott.csv")


    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    catch_crashes(os.path.dirname(os.path.normpath(output_folder)), "dates")

    # Echoue tout de suite si la taxonomie n'est pas en place, plutot qu'apres
    # la construction des tables d'organismes.
    resolve_ott_dir(args.ott_dir, args.timetree_dir)



    #Process table


    output_alt = os.path.join(output_folder, "gene_organism_table_alt.csv")
    output_can = os.path.join(output_folder, "gene_organism_table_can.csv")
    print("Creating organism tables alt")
    species_set_alt = create_gene_organism_table(msa_alt_file, s_exon_file, output_alt, args.timetree_dir)
    print("Creating organism tables can")
    species_set_can = create_gene_organism_table(msa_can_file, s_exon_file, output_can, args.timetree_dir)

    seed_alt, seed_can = controle_absence_de_seed(output_alt, output_can)
    print("[INFO] sequences de seed : %d du cote absent, %d du cote present"
          % (seed_alt, seed_can))

    combined_table = os.path.join(output_folder, "combined_species_table.tsv")


    create_combined_species_table(species_set_alt, species_set_can, combined_table)

    newick_file = os.path.join(output_folder, "tree_raw.nwk")
    v1_nwk = os.path.join(output_folder, "tree_inter.nwk")
    final_nwk = os.path.join(output_folder, "final_tree.nwk")
    output_tsv_path = os.path.join(output_folder, "pastml_data.tsv")
    tree_file = os.path.join(output_folder, "final_tree_pastml", "named.tree_final_tree.nwk")


    fetch_ott_ids_from_combined_table(
        combined_table,
        ott_to_csv,
        genus_mandatory=False,
        ott_dir=args.ott_dir,
        timetree_dir=args.timetree_dir,
    )
    build_newick_from_taxo(ott_to_csv, newick_file)
    format_tree_for_pastML(newick_file, v1_nwk)
    clean_tree_and_format_tsv(v1_nwk, combined_table, final_nwk, output_tsv_path)



    #Incraese output_alt and output_can to include full taxonomy
    output_alt_full = os.path.join(output_folder, "gene_organism_table_alt_full.csv")
    output_can_full = os.path.join(output_folder, "gene_organism_table_can_full.csv")

    enriched_can_alt(output_can, msa_can_file, ott_to_csv, output_can_full, table_kind="can")
    enriched_can_alt(output_alt, msa_alt_file, ott_to_csv, output_alt_full, table_kind="alt")


    tt_files = _find_timetree_files(args.timetree_dir) if args.timetree_dir else None

    # Methode par defaut. Exon saute : Hard Dollo des que les arbres TimeTree sont
    # la, Sankoff sinon. Formes exclusives : fitch, la date etant le MRCA des
    # porteurs de chaque forme.
    method = args.reconstruction_method
    if method is None:
        method = "fitch" if not is_cassette else "hard_dollo" if tt_files else "sankoff"
        print(f"[INFO] reconstruction method (default): {method}")

    if method in ("hard_dollo", "pastml") and tt_files is None:
        # Retomber en silence sur une AUTRE methode de reconstruction change la
        # date publiee sans que personne le voie. On s'arrete.
        sys.exit(
            f"[ERROR] --reconstruction_method {method} needs a usable --timetree_dir.\n"
            f"        Expected under it: Time_tree/'TimeTree v5 Final.nwk',\n"
            f"        Time_tree/'TTOL v5.1 Species Tree - Internal NCBI ID Labelled.nwk'\n"
            f"        and ncbi_taxonomy/names.dmp.\n"
            f"        Given: {args.timetree_dir or '(nothing)'}"
        )

    try :
        if method in ("hard_dollo", "pastml"):
            dated_nwk = os.path.join(output_folder, "tree_dated.nwk")
            dated_tree = build_dated_tree(final_nwk, ott_to_csv, tt_files)
            dated_tree.write(outfile=dated_nwk, format=1)
            print(f"[OK] Dated tree written to {dated_nwk}")
            if method == "hard_dollo":
                if is_cassette:
                    # Le garde-fou ne s'applique QUE si la seed existe bien : un
                    # seed_CAN.fasta introuvable est un probleme de chemin, pas une
                    # seed eliminee, et ne doit pas faire echouer la datation.
                    _anchors = _query_anchor_genus(output_folder)
                    if True:
                        emergence_node = reconstruct_hard_dollo(
                            dated_tree, output_tsv_path, output_folder,
                            os.path.join(output_folder, "date.txt"), ott_to_csv,
                            omic=args.omic, anchor_genera=_anchors
                        )
                else:
                    emergence_node = reconstruct_hard_dollo_mex(
                        dated_tree, output_tsv_path, output_folder,
                        os.path.join(output_folder, "date.txt"), ott_to_csv,
                        omic=args.omic
                    )
            else:
                emergence_node = reconstruct_pastml(
                    dated_tree, output_tsv_path, output_folder,
                    os.path.join(output_folder, "date.txt"), ott_to_csv,
                    args.event_type, omic=args.omic
                )
        elif is_cassette:
            emergence_node = reconstruct_sankoff_cassette(
                final_nwk, output_tsv_path, output_folder,
                os.path.join(output_folder, "date.txt"), ott_to_csv
            )
        else:
            reconstruct_fitch_parsimony(final_nwk, output_tsv_path, output_folder, method="DELTRAN")
            emergence_node = detect_ancestral_and_emergence(tree_file, ott_to_csv, os.path.join(output_folder, "date.txt"))
        # Ancien rendu circulaire ETE3 complet (annotated_tree.png/svg) : OFF par
        # défaut (trop lourd). La représentation simplifiée est produite en aval
        # par make_simple_trees_asis. Réactivable avec --render-full-tree.
        if args.render_full_tree:
            png_path = os.path.join(output_folder, "annotated_tree.png")
            svg_path = os.path.join(output_folder, "annotated_tree.svg")
            png_ok = False
            try:
                # emergence_node peut être un nom unique (cassette/hard_dollo/pastml)
                # ou une liste de noms (MEX fitch : une émergence par forme).
                if isinstance(emergence_node, (list, tuple)):
                    _emerg_names = list(emergence_node) or None
                else:
                    _emerg_names = [emergence_node] if emergence_node else None
                render_annotated_tree(
                    tree_file,
                    png_path,
                    emergence_node_names=_emerg_names
                )
                png_ok = True
            except Exception as e:
                print(f"[WARN] PNG render failed: {e}")
            # Build SVG by embedding PNG as base64 — guarantees identical appearance, no PIL needed
            if png_ok:
                try:
                    import base64
                    import struct
                    with open(png_path, "rb") as fh:
                        raw = fh.read()
                    # PNG IHDR: bytes 16-20 = width, 20-24 = height (big-endian uint32)
                    w = struct.unpack(">I", raw[16:20])[0]
                    h = struct.unpack(">I", raw[20:24])[0]
                    b64 = base64.b64encode(raw).decode()
                    svg_content = (
                        f'<svg xmlns="http://www.w3.org/2000/svg" '
                        f'width="{w}" height="{h}">\n'
                        f'  <image href="data:image/png;base64,{b64}" '
                        f'width="{w}" height="{h}"/>\n'
                        f'</svg>\n'
                    )
                    with open(svg_path, "w") as fh:
                        fh.write(svg_content)
                except Exception as e:
                    print(f"[WARN] SVG from PNG failed: {e}")
            else:
                try:
                    render_annotated_tree(
                        tree_file,
                        svg_path,
                        emergence_node_names=[emergence_node] if emergence_node else None
                    )
                except Exception as e:
                    print(f"[WARN] SVG render failed: {e}")

    
   
    except Exception as e:
        print(f"[ERROR] Failed to process tree: {e}") 
        write_failure(os.path.dirname(os.path.normpath(output_folder)), "dates", "CRASH", f"{type(e).__name__}: {e}")
        with open(os.path.join(output_folder, "final_tree.nwk"), "w") as f:
            f.write("")
        if not os.path.exists(os.path.join(output_folder, "date.txt")):
            with open(os.path.join(output_folder, "date.txt"), "w") as f:
                f.write("Root clade : Unknown\n")
                f.write("Root age : Unknown\n")
                f.write("Emergence clade : Unknown\n")
                f.write("Emergence age : Unknown\n")





if __name__ == "__main__":
    main()
