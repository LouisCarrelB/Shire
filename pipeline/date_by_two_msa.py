#!/usr/bin/env python3
import argparse
import csv
import json
import os
import re
import subprocess
import sys
from io import StringIO
from collections import defaultdict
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

from ete3 import Tree, TreeStyle, NodeStyle, TextFace, RectFace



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

def get_organism_info(uniprot_id_or_list, timeout=5):
    """
    Récupère le nom scientifique d’un UniProtKB AC (A…), ou d’une entrée UniParc (UPI…).
    Accepte un ID unique ou une liste d'IDs, et renvoie un string ou une liste.
    Retourne 'Unknown' si échec ou timeout.
    """
    # Mode batch: liste/tuple d'IDs -> liste de résultats alignée
    if isinstance(uniprot_id_or_list, (list, tuple)):
        results = []
        for uid in uniprot_id_or_list:
            results.append(get_organism_info(uid, timeout=timeout))
        return results

    uniprot_id = uniprot_id_or_list

    try:
        # 1) UniParc
        if uniprot_id.startswith("UPI"):
            url = f"https://rest.uniprot.org/uniparc/{uniprot_id}.json"
            r = session.get(url, timeout=timeout)
            r.raise_for_status()
            parc = r.json()
            xrefs = parc.get("uniParcCrossReferences", [])
            if xrefs:
                sci = xrefs[0].get("organism", {}).get("scientificName")
                if sci:
                    return sci

        # 2) UniProtKB
        else:
            url = f"https://www.ebi.ac.uk/proteins/api/proteins/{uniprot_id}"
            r = session.get(url, timeout=timeout)
            r.raise_for_status()
            prot = r.json().get("organism", {})
            return get_organism_name(prot)

    except (ReadTimeout, ConnectionError):
        # timeout ou perte de connexion, on retente via le Retry configuré
        return "Unknown"
    except HTTPError:
        # 404, 5xx non résolus par le retry
        return "Unknown"
    except Exception:
        return "Unknown"

    return "Unknown"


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




def dict_to_newick(node_dict: dict, depth=0) -> str:
    parts = []
    for taxon, subtree in sorted(node_dict.items()):
        if subtree:
            child_str = dict_to_newick(subtree, depth + 1)
            parts.append(f"({child_str}){escape_taxon(taxon)}")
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


def create_gene_organism_table(msa_file, csv_file, output_file):
    """
    Charge un MSA FASTA, récupère pour chaque enregistrement :
    - GeneID (seq_id)
    - Organism (nom formaté)
    - full_taxonomy (depuis extract_id ou 'Unknown')
    - bit/res, miss_inser, e_value (si présents dans la description)
    Sauvegarde un TSV avec colonnes GeneID, Organism, full_taxonomy, bit/res, miss_inser, e_value.
    Retourne l'ensemble des organismes uniques formatés.
    """

    # Charger le dictionnaire Species-GeneID
    species_gene_dict = create_species_gene_dict(csv_file)

    results = []
    species_set = set()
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
    if pending_ids:
        unique_ids = list(dict.fromkeys(pending_ids))
        chunk_size = 200
        for i in range(0, len(unique_ids), chunk_size):
            chunk = unique_ids[i:i + chunk_size]
            chunk_res = get_organism_info(chunk) or []
            for uid, org in zip(chunk, chunk_res):
                org_map[uid] = org or "Unknown"

    # Construction finale (même output qu'avant)
    for item in records_cache:
        seq_id = item["seq_id"]
        organism_name = item["organism_name"]
        if not organism_name:
            organism_name = org_map.get(seq_id, "Unknown")

        if organism_name and organism_name != "Unknown":
            formatted_name = format_species_name(organism_name)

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
                "e_value": e_val.group(1) if e_val else "NA"
            })
            species_set.add(formatted_name)

    with open(output_file, mode="w", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=["GeneID", "Organism", "full_taxonomy", "bit/res", "miss_inser", "e_value"],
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

def create_combined_species_table(
    species_set_alt, species_set_can,
    output_file,
    cassette_event=False
):
    """
    Version simple (colonnes identiques à l’original) qui évite les confusions :
    - Une ligne par (Species, macroclade) en interne, MAIS on écrit Species tel quel.
    - Donc plusieurs lignes 'Species' identiques possibles, chacune avec sa taxo cohérente.
    Colonnes écrites : Species, Presence, GeneIDs_ALT, GeneIDs_CAN, full_taxonomy
    """
    folder = os.path.dirname(output_file)
    alt_csv = os.path.join(folder, "gene_organism_table_alt.csv")
    can_csv = os.path.join(folder, "gene_organism_table_can.csv")

    gene_map_alt = defaultdict(list)   # key = (Species, Macro) -> [GeneID]
    gene_map_can = defaultdict(list)
    tax_map      = defaultdict(list)   # key = (Species, Macro) -> [tax strings]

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
    else:
        print(f"Warning: CAN metadata CSV not found: {can_csv}")

    # Presence par (Species, Macro) — évite toute fusion inter-macro
    keys_alt = set(gene_map_alt.keys())
    keys_can = set(gene_map_can.keys())
    if cassette_event:
        all_keys = keys_alt | keys_can
        combined = {k: ('CAN' if k in keys_can else 'ALT') for k in all_keys}
    else:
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
            fieldnames=['Species', 'Presence', 'GeneIDs_ALT', 'GeneIDs_CAN', 'full_taxonomy'],
            delimiter='\t'
        )
        writer.writeheader()
        # tri lisible : par Species puis Presence
        order = {'CAN':0,'ALT':1,'BOTH':2}
        for (sp, macro), presence in sorted(combined.items(), key=lambda kv: (kv[0][0], order.get(kv[1], 9))):
            gids_alt = ','.join(sorted(set(gene_map_alt.get((sp, macro), [])))) or 'NA'
            gids_can = ','.join(sorted(set(gene_map_can.get((sp, macro), [])))) or 'NA'
            taxes = ';'.join(sorted(set(tax_map.get((sp, macro), ['Unknown']))))
            writer.writerow({
                'Species': sp,                 # <— pas de suffixe, pas de macro ajouté
                'Presence': presence,
                'GeneIDs_ALT': gids_alt,
                'GeneIDs_CAN': gids_can,
                'full_taxonomy': taxes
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

    # 5) Collapse nœuds à 1 enfant
    for node in tree.traverse("postorder"):
        if not node.is_leaf() and len(node.children) == 1:
            child = node.children[0]
            child.dist += node.dist
            node.delete()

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

def run_PastML(final_nwk, output_tsv_path, output_folder, name="Presence"):
    os.makedirs(output_folder, exist_ok=True)
    pastml_output_path = os.path.join(output_folder, "pastml_results")
    pastml_command = [
        "pastml",
        "--tree",          final_nwk,
        "--data",          output_tsv_path,
        "--columns",       name,          # Presence (ou autre)
        "--prediction_method", "DELTRAN",
        "--upload_to_itol",               # ← génère les fichiers iTOL
        # "--itol_id", "AB12CDE34F",      # clé Batch-upload iTOL (optionnel)
        # "--itol_project", "PastML_runs",# projet iTOL (optionnel)
        "-o", pastml_output_path
    ]

  
    print(" ".join(pastml_command))  # Affiche la commande exacte

    try:
        result = subprocess.run(
            pastml_command,
            check=True,
            capture_output=True,
            text=True
        )
        print("[OK] PastML executed successfully.")
        print(result.stdout)  # Affiche la sortie normale

    except subprocess.CalledProcessError as e:
        print("[ERREUR] PastML a échoué avec le code de retour", e.returncode)
        print("[STDERR]")
        print(e.stderr)
        print("[STDOUT]")
        print(e.stdout)
        raise RuntimeError("Erreur lors de l'exécution de PastML.")

    return pastml_output_path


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

        # Vérifie si tous les identifiants sont trouvés
        missing_ids = data.get("missing_ids", [])
        if missing_ids:
            print(f"[WARN] Identifiants manquants dans TimeTree : {missing_ids}")
            return "Unknown"

        precomputed_age = data.get("precomputed_age")
        if precomputed_age is None:
            print(f"[INFO] Aucun âge précalculé disponible pour : {species_ids_or_names}")
            return "Unknown"

        return precomputed_age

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
    ott_to_ncbi = dict(zip(df["OTT ID"].astype(str), df["NCBI"].astype(str)))

    # Charger l'arbre
    tree = Tree(newick_file, format=1)

    if clade_name:
        clade_node = tree.search_nodes(name=clade_name)
        if not clade_node:
            raise ValueError(f"Clade '{clade_name}' not found in the tree.")
        tree = clade_node[0]

    # Identifier deux espèces distantes
    leaves = tree.get_leaves()
    if len(leaves) < 2:
        raise ValueError("Tree must contain at least two leaves to find a root clade.")
    speciesA, speciesB = leaves[0].name, leaves[-1].name

    # Trouver leur MRCA
    mrca = tree.get_common_ancestor(speciesA, speciesB)
    clade_label = mrca.name if mrca.name else "unnamed_clade"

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


def detect_ancestral_and_emergence(tree_file,csv_ott, output_file,  state1="ALT", state2="CAN", combined_state="BOTH"):
    tree = Tree(tree_file, format=1)
    root = tree.get_tree_root()
    output_lines = []
    clade_root, age_root = find_root_clade_and_age(tree_file, csv_ott)
    output_lines.append(f"Root clade: {clade_root}\nRoot age: {age_root} MYA")
    # Détermination de l'état ancestral
    ancestral_state = None
    target_state = None
    if hasattr(root, "Presence"):
        presence = root.Presence
    else:
        presence = ""
    if state1 in presence and state2 in presence:
        output_lines.append("Ancestral: BOTH")
    elif state1 in presence:
        ancestral_state = state1
        target_state = state2
        output_lines.append(f"Ancestral: {ancestral_state}")
    elif state2 in presence:
        ancestral_state = state2
        target_state = state1
        output_lines.append(f"Ancestral: {ancestral_state}")
    else:
        child_states = [child.Presence for child in root.children if hasattr(child, "Presence")]
        if any(combined_state in child for child in child_states):
            for child in root.children:
                if hasattr(child, "Presence") and combined_state in child.Presence:
                    descendant_states = [grandchild.Presence for grandchild in child.traverse("postorder") if hasattr(grandchild, "Presence")]
                    if descendant_states and all(state1 in state for state in descendant_states if combined_state in state):
                        ancestral_state = state2
                        target_state = state1
                        output_lines.append(f"Ancestral: {ancestral_state} (inferred from BOTH -> {state1})")
                        break
                    elif descendant_states and all(state2 in state for state in descendant_states if combined_state in state):
                        ancestral_state = state1
                        target_state = state2
                        output_lines.append(f"Ancestral: {ancestral_state} (inferred from BOTH -> {state2})")
                        break
            else:
                output_lines.append("Ancestral: None")
                with open(output_file, "w", encoding='utf-8') as file:
                    file.write("\n".join(output_lines))
                return None
        else:
            output_lines.append("Ancestral: None")
            with open(output_file, "w", encoding='utf-8') as file:
                file.write("\n".join(output_lines))
            return None

    # Détection de l'émergence
    emergence_clade = None
    if ancestral_state is None or target_state is None:
        output_lines.append("Emergence: Cannot be determined (ambiguous ancestral state)")
    else:
        candidate_nodes = [
            node for node in root.traverse("postorder")
            if hasattr(node, "Presence") and ((target_state in node.Presence or combined_state in node.Presence) and ancestral_state not in node.Presence)
        ]
        if not candidate_nodes:
            output_lines.append("Emergence: None")
        else:
            if len(candidate_nodes) == 1:
                emergence_clade = candidate_nodes[0]
            else:
                emergence_clade = tree.get_common_ancestor(candidate_nodes)
            clade_emerg, age_emerg = find_root_clade_and_age(tree_file,csv_ott, emergence_clade.name)
            output_lines.append(f"Emergence: {emergence_clade.name}")
            output_lines.append(f"Date Emergence: {age_emerg} MYA\nClade Emergence: {clade_emerg}")
    with open(output_file, "w", encoding='utf-8') as file:
        file.write("\n".join(output_lines))
    if emergence_clade:
        return emergence_clade.name
    else:
        return None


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



def fetch_ott_ids_from_combined_table(
    combined_table_path: str,
    output_csv_path: str,
    genus_mandatory: bool = False,         # Deprecated old behavior: genus-only lookup first
    skip_metagenome: bool = False          # optional: if True, metagenome rows get empty OTT/taxo/NCBI
) -> pd.DataFrame:
    taxonomy_tsv_path = "/store/carrelbl/ott_data/ott3.7/taxonomy.tsv"
    synonyms_tsv_path = "/store/carrelbl/ott_data/ott3.7/synonyms.tsv"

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

    combined_df = pd.read_csv(combined_table_path, sep="\t")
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
        matches = _collect_matches(full_q_lower)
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


def main():
    parser = argparse.ArgumentParser(
        description="Script pour dater à partir de deux fichiers MSA et d'un fichier s_exon."
    )
    parser.add_argument("output_folder", help="Répertoire de sortie")
    parser.add_argument("msa_alt_file", help="Fichier MSA ALT")
    parser.add_argument("msa_can_file", help="Fichier MSA CAN")
    parser.add_argument("s_exon_file", help="Fichier s_exon (table thoraxe)")
    parser.add_argument("--a3m", help="path to a3m", action="store_true", default=False)
    args = parser.parse_args()

    output_folder = args.output_folder
    msa_alt_file = args.msa_alt_file
    msa_can_file = args.msa_can_file
    s_exon_file = args.s_exon_file
    ott_to_csv = os.path.join(output_folder, "species_to_ott.csv")


    if not os.path.exists(output_folder):
        os.makedirs(output_folder)



    #Process table


    output_alt = os.path.join(output_folder, "gene_organism_table_alt.csv")
    output_can = os.path.join(output_folder, "gene_organism_table_can.csv")
    print("Creating organism tables alt")
    species_set_alt = create_gene_organism_table(msa_alt_file, s_exon_file, output_alt)
    print("Creating organism tables can")
    species_set_can = create_gene_organism_table(msa_can_file, s_exon_file, output_can)

    combined_table = os.path.join(output_folder, "combined_species_table.tsv")


    create_combined_species_table(species_set_alt, species_set_can, combined_table, cassette_event=False)

    newick_file = os.path.join(output_folder, "tree_raw.nwk")
    v1_nwk = os.path.join(output_folder, "tree_inter.nwk")
    final_nwk = os.path.join(output_folder, "final_tree.nwk")
    output_tsv_path = os.path.join(output_folder, "pastml_data.tsv")
    tree_file = os.path.join(output_folder, "final_tree_pastml", "named.tree_final_tree.nwk")


    fetch_ott_ids_from_combined_table(
        combined_table,
        ott_to_csv,
        genus_mandatory=False,
    )
    build_newick_from_taxo(ott_to_csv, newick_file)
    format_tree_for_pastML(newick_file, v1_nwk)
    clean_tree_and_format_tsv(v1_nwk, combined_table, final_nwk, output_tsv_path)



    #Incraese output_alt and output_can to include full taxonomy
    output_alt_full = os.path.join(output_folder, "gene_organism_table_alt_full.csv")
    output_can_full = os.path.join(output_folder, "gene_organism_table_can_full.csv")

    enriched_can_alt(output_can, msa_can_file, ott_to_csv, output_can_full, table_kind="can")
    enriched_can_alt(output_alt, msa_alt_file, ott_to_csv, output_alt_full, table_kind="alt")


    try :
            #Run PastM
        run_PastML(final_nwk, output_tsv_path, output_folder)
            #Detect emergence node and plot tree
        emergence_node = detect_ancestral_and_emergence(tree_file, ott_to_csv,os.path.join(output_folder, "date.txt"))
        png_path = os.path.join(output_folder, "annotated_tree.png")
        svg_path = os.path.join(output_folder, "annotated_tree.svg")
        png_ok = False
        try:
            render_annotated_tree(
                tree_file,
                png_path,
                emergence_node_names=[emergence_node] if emergence_node else None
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
