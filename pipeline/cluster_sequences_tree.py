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
import matplotlib.pyplot as plt

from Bio import AlignIO, Entrez, Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import PairwiseAligner, substitution_matrices

from ete3 import Tree, TreeStyle, NodeStyle, TextFace, RectFace

from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score

from requests.adapters import HTTPAdapter
from requests.exceptions import ReadTimeout, ConnectionError, HTTPError
from urllib3.util.retry import Retry

#####################################################

# ----- 1) Initialisation de l’aligneur global BLOSUM62 -----
aligner = PairwiseAligner(mode="global")
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score   = -10
aligner.extend_gap_score = -0.5

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
def nettoyer_sequence(seq: str) -> str:
    # 1) convertir en majuscules
    s = seq.upper()
    # 2) ne garder que les AAs valides
    return "".join([aa for aa in s if aa in VALID_AA])

def build_dist_matrix(seqs: list[str]) -> np.ndarray:


    # nettoyage
    cleans = [nettoyer_sequence(s) for s in seqs]
    selfs  = [aligner.score(c, c) for c in cleans]

    n = len(cleans)
    D = np.zeros((n, n), float)
    for i in range(n):
        for j in range(i+1, n):
            sij        = aligner.score(cleans[i], cleans[j])
            D[i, j]    = selfs[i] + selfs[j] - 2*sij
            D[j, i]    = D[i, j]
    return D

def auto_cluster(
    seqs: list[str],
    K_max: int = 10,
    sensitivity: float | None = None
) -> tuple[np.ndarray,int]:
    """
    Si `sensitivity` est None → on fait l'ancien auto‐K via silhouette (K ≤ K_max).
    Si `sensitivity` est un float entre 0 et 1 → on coupe l'arbre à hauteur 
    = sensitivity * max(distance) (plus sensitivity grand = plus de clusters).
    Retourne (labels, nb_clusters).
    """
    D = build_dist_matrix(seqs)
    Z = linkage(squareform(D), method="average")
    # ---------------------------------------------------
    if sensitivity is not None:
        # hauteur de coupe = percentile sensitivity de toutes les distances
        # on récupère les distances des fusions dans Z[:,2]
        max_d = Z[:,2].max()
        threshold = sensitivity * max_d
        labels = fcluster(Z, threshold, criterion="distance")
        return labels, len(set(labels))
    # ---------------------------------------------------
    # sinon, on retombe sur silhouette automatique
    best_k, best_s = None, -1.0
    for k in range(2, min(K_max, len(seqs)) + 1):
        labs = fcluster(Z, k, criterion="maxclust")
        if len(set(labs)) < 2:
            continue
        s = silhouette_score(D, labs, metric="precomputed")
        if s > best_s:
            best_k, best_s = k, s
    if best_k is None:
        best_k = 2 if len(seqs) >= 2 else 1
    labels = fcluster(Z, best_k, criterion="maxclust")
    return labels, best_k

def cluster_msa_to_tsv(msa_path: str, out_tsv: str) -> str | None:
    """Lit le MSA, skip si <2 seq non-gaps, clusterise, écrit Seq_ID↔Cluster."""
    recs = list(SeqIO.parse(msa_path, "fasta"))
    recs = [r for r in recs if any(c!='-' for c in str(r.seq))]
    if len(recs)<2:
        print(f"[WARN] {os.path.basename(msa_path)} <2 séquences non-gaps, skip")
        return None
    ids  = [r.id for r in recs]
    seqs = [str(r.seq) for r in recs]
    labs,k = auto_cluster(seqs, K_max=50, sensitivity=0.12)
    df = pd.DataFrame({"Seq_ID": ids, "Cluster": labs})
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"[INFO] Clustered {len(ids)} seq → {k} clusters → {out_tsv}")
    return out_tsv

# --------------------------------------------------------------------- #
# Regex pré-compilés
_BIT_RE       = re.compile(r"bit=([0-9]*\.?[0-9]+)")
_BIT_res_RE   = re.compile(r"bit/res=([0-9]*\.?[0-9]+)")
_EVAL_RE      = re.compile(r"[Ee]value=([0-9]*\.?[0-9]+(?:[eE][-+]?\d+)?)")
_INSER_RE     = re.compile(r"insertions=([0-9]*\.?[0-9]+)")
_MISS_INS_RE  = re.compile(r"miss_inser=([0-9]*\.?[0-9]+)")




def complete_csv_enriched(msa_can_file, msa_alt_file, enriched_path, threshold=1):
    """
    Enrichit `enriched_path` avec :
      · is_alt_filtered / is_can_filtered         (filtrage sur bit/res > threshold)
      · BIT_score_ALT / BIT_score_CAN             (bit brut)
      · BIT_res_score_ALT / BIT_res_score_CAN     (bit par résidu)
      · E_value_ALT / E_value_CAN
      · insertions_ALT / insertions_CAN
      · miss_inser_ALT / miss_inser_CAN
    """

    print(f"[1] Lecture du TSV existant : {enriched_path}")
    df = pd.read_csv(enriched_path, sep="\t", dtype=str).fillna("")
    print(f"[1] {len(df)} lignes lues\n")

    # ------------------------------------------------------------------ #
    print(f"[2] Construction des dictionnaires de scores pour CAN : {msa_can_file}")
    def build_score_dicts(msa_file):
        print(f"    ➜ parsing {msa_file}")
        bit_d, bitres_d, eval_d, ins_d, miss_d = {}, {}, {}, {}, {}
        for rec in SeqIO.parse(msa_file, "fasta"):
            desc = rec.description
            # bit
            m = _BIT_RE.search(desc)
            bit = float(m.group(1)) if m else 0.0
            bit_d[rec.id] = bit
            # bit/res
            m = _BIT_res_RE.search(desc)
            bitres = float(m.group(1)) if m else 0.0
            bitres_d[rec.id] = bitres
            # e-value
            m = _EVAL_RE.search(desc)
            evalv = float(m.group(1)) if m else None
            eval_d[rec.id] = evalv
            # insertions
            m = _INSER_RE.search(desc)
            ins = int(m.group(1)) if m else None
            ins_d[rec.id] = ins
            # miss_inser
            m = _MISS_INS_RE.search(desc)
            miss = int(m.group(1)) if m else None
            miss_d[rec.id] = miss

            print(f"      - {rec.id}: bit={bit}, bit/res={bitres}, e={evalv}, ins={ins}, miss={miss}")
        print(f"    ← {len(bit_d)} séquences scannées\n")
        return bit_d, bitres_d, eval_d, ins_d, miss_d

    bit_can, bitres_can, eval_can, inser_can, miss_can = build_score_dicts(msa_can_file)
    bit_alt, bitres_alt, eval_alt, inser_alt, miss_alt = build_score_dicts(msa_alt_file)

    # ------------------------------------------------------------------ #
    print("[3] Définition des helpers summarize_flags & concat_scores\n")
    def summarize_flags(ids, bitres_map):
        #print(f"    summarizing flags pour IDs {ids}")
        if not ids:
            return ""
        flags = [bitres_map.get(i, 0.0) > threshold for i in ids]
        #print(f"      → flags: {flags}")
        res = "YES" if all(flags) else "NO" if not any(flags) else "Ambiguite"
        #print(f"      → résumé: {res}")
        return res

    def concat_scores(ids, score_map):
        #print(f"    concat_scores pour {ids}")
        vals = [score_map.get(i) for i in ids if i in score_map]
        #print(f"      → valeurs brutes: {vals}")
        vals_filtered = [str(v) for v in vals if v is not None]
        #print(f"      → filtrées (pas None): {vals_filtered}")
        joined = ",".join(vals_filtered)
        #print(f"      → join: '{joined}'")
        return joined

    # ------------------------------------------------------------------ #
    #print("[4] Enrichissement ligne par ligne")
    is_alt, is_can = [], []
    bit_alt_col, bit_can_col = [], []
    bitres_alt_col, bitres_can_col = [], []
    eval_alt_col, eval_can_col = [], []
    inser_alt_col, inser_can_col = [], []
    miss_alt_col, miss_can_col = [], []

    for idx, row in df.iterrows():
        #print(f"\n  Ligne #{idx}: Presence={row.get('Presence')}, GeneIDs_ALT={row.get('GeneIDs_ALT')}, GeneIDs_CAN={row.get('GeneIDs_CAN')}")
        pres = (row.get("Presence", "") or "").upper()
        alt_ids = [x.strip() for x in row.get("GeneIDs_ALT", "").split(",") if x.strip()]
        can_ids = [x.strip() for x in row.get("GeneIDs_CAN", "").split(",") if x.strip()]
        #print(f"    → alt_ids = {alt_ids}")
        #print(f"    → can_ids = {can_ids}")

        # bit / bitres / e-value / insertion / miss_inser
        bit_alt_col.append(concat_scores(alt_ids, bit_alt))
        bit_can_col.append(concat_scores(can_ids, bit_can))
        bitres_alt_col.append(concat_scores(alt_ids, bitres_alt))
        bitres_can_col.append(concat_scores(can_ids, bitres_can))
        eval_alt_col.append(concat_scores(alt_ids, eval_alt))
        eval_can_col.append(concat_scores(can_ids, eval_can))
        inser_alt_col.append(concat_scores(alt_ids, inser_alt))
        inser_can_col.append(concat_scores(can_ids, inser_can))
        miss_alt_col.append(concat_scores(alt_ids, miss_alt))
        miss_can_col.append(concat_scores(can_ids, miss_can))

        # filtres sur bit/res
        if pres == "ALT":
            print("    → cas PRESENCE = ALT")
            is_can.append("Abs")
            is_alt.append(summarize_flags(alt_ids, bitres_alt))
        elif pres == "CAN":
            print("    → cas PRESENCE = CAN")
            is_alt.append("Abs")
            is_can.append(summarize_flags(can_ids, bitres_can))
        else:
            print("    → cas PRESENCE = BOTH/OTHER")
            is_alt.append(summarize_flags(alt_ids, bitres_alt))
            is_can.append(summarize_flags(can_ids, bitres_can))

    # ------------------------------------------------------------------ #
    print("\n[5] Injection des nouvelles colonnes dans le DataFrame")
    df["is_alt_filtered"]   = is_alt
    df["is_can_filtered"]   = is_can
    df["BIT_score_ALT"]     = bit_alt_col
    df["BIT_score_CAN"]     = bit_can_col
    df["BIT_res_score_ALT"] = bitres_alt_col
    df["BIT_res_score_CAN"] = bitres_can_col
    df["E_value_ALT"]       = eval_alt_col
    df["E_value_CAN"]       = eval_can_col
    df["insertions_ALT"]    = inser_alt_col
    df["insertions_CAN"]    = inser_can_col
    df["miss_inser_ALT"]    = miss_alt_col
    df["miss_inser_CAN"]    = miss_can_col

    # ------------------------------------------------------------------ #
    print(f"[6] Écriture du DataFrame enrichi dans {enriched_path}")
    df.to_csv(enriched_path, sep="\t", index=False)
    print("[6] Terminé.\n")


def run_cluster_pastml(
    msa_alt: str,
    msa_can: str,
    gene2org_alt_csv: str,
    gene2org_can_csv: str,
    combined_table_tsv: str,
    combined_newick: str,
    output_folder: str,
    pastML: bool = False
):
    """
    1) Clusters ALT/CAN -> species_cluster tables + pruning/PastML + annotated trees
    2) Produit deux tables de résumé de clusters :
       - alt_cluster_summary.tsv, can_cluster_summary.tsv (Cluster_ID, Sequences, uniq_sequence)
    3) Enrichit la table combinée (combined_table_tsv) avec Cluster_ID_ALT et Cluster_ID_CAN
       et la sauvegarde dans combined_species_table_enriched.tsv

    Retourne les chemins :
      (enriched_combined, alt_summary, can_summary)
    """
    cluster_dir = os.path.join(output_folder, "cluster")
    os.makedirs(cluster_dir, exist_ok=True)

    # --- 1) ALT clusters ---
    alt_tsv = os.path.join(cluster_dir, "alt_clusters.tsv")
    alt_res = cluster_msa_to_tsv(msa_alt, alt_tsv)
    df_join_alt = None
    alt_summary = None
    if alt_res:
        df_alt = pd.read_csv(alt_res, sep="\t", dtype=str)
        df_map_alt = pd.read_csv(gene2org_alt_csv,sep="\t", dtype=str)
        print(df_map_alt)
        df_join_alt = df_alt.merge(df_map_alt, left_on="Seq_ID", right_on="GeneID", how="inner")
        out_alt_table = os.path.join(cluster_dir, "alt_species_cluster.tsv")
        df_join_alt = df_join_alt.rename(columns={"Organism": "Species", "Cluster": "Presence"})
        df_join_alt[["Species","Presence"]].to_csv(out_alt_table, sep="\t", index=False)

        # mapping cluster -> list of Seq_IDs
        alt_seq_map = df_join_alt.groupby("Presence")["Seq_ID"].unique().to_dict()
        # load sequences from ALT MSA
        alt_seq_dict = {rec.id: str(rec.seq) for rec in SeqIO.parse(msa_alt, "fasta")}
        # build summary rows with uniq_sequence
        alt_rows = []
        for cid, seqids in alt_seq_map.items():
            seq_list = [alt_seq_dict.get(sid, "") for sid in seqids]
            uniq_seqs = sorted(set(seq_list))
            alt_rows.append({
                "Cluster_ID": cid,
                "Sequences": ",".join(seqids),
                "uniq_sequence": ";".join(uniq_seqs)
            })
        alt_summary = os.path.join(cluster_dir, "alt_cluster_summary.tsv")
        pd.DataFrame(alt_rows).to_csv(alt_summary, sep="\t", index=False)

        # prune + PastML
        pruned_alt = os.path.join(cluster_dir, "alt.pruned.nwk")
        filtered_alt = os.path.join(cluster_dir, "filtered_alt.tsv")

        

        #Run PastML can bug because of the number of cluster compare to the number of leaf in this case we just skip this step
        if pastML :
            try :
                clean_tree_and_format_tsv(combined_newick, out_alt_table, pruned_alt, filtered_alt)
                run_PastML(pruned_alt, filtered_alt, os.path.join(cluster_dir, "pastml_alt"), name="Presence")
                tree_file = os.path.join(cluster_dir, "alt.pruned_pastml", "named.tree_alt.pruned.nwk")
                render_annotated_tree(tree_file, os.path.join(output_folder, "annotated_tree_alt.png"))
            except Exception as e:
                print(f"[WARN] PastML failed in clusters tree for {msa_alt}, skipping tree rendering.")
                tree_file = None

        else :
            print("[INFO] PastML cluster is disabled for this run")
            tree_file = None

    # --- 2) CAN clusters ---
    can_tsv = os.path.join(cluster_dir, "can_clusters.tsv")
    can_res = cluster_msa_to_tsv(msa_can, can_tsv)
    df_join_can = None
    can_summary = None
    if can_res:
        df_can = pd.read_csv(can_res, sep="\t", dtype=str)
        df_map_can = pd.read_csv(gene2org_can_csv, sep="\t",dtype=str)
        df_join_can = df_can.merge(df_map_can, left_on="Seq_ID", right_on="GeneID", how="inner")
        out_can_table = os.path.join(cluster_dir, "can_species_cluster.tsv")
        df_join_can = df_join_can.rename(columns={"Organism": "Species", "Cluster": "Presence"})
        df_join_can[["Species","Presence"]].to_csv(out_can_table, sep="\t", index=False)

        # mapping cluster -> list of Seq_IDs
        can_seq_map = df_join_can.groupby("Presence")["Seq_ID"].unique().to_dict()
        # load sequences from CAN MSA
        can_seq_dict = {rec.id: str(rec.seq) for rec in SeqIO.parse(msa_can, "fasta")}
        # build summary rows with uniq_sequence
        can_rows = []
        for cid, seqids in can_seq_map.items():
            seq_list = [can_seq_dict.get(sid, "") for sid in seqids]
            uniq_seqs = sorted(set(seq_list))
            can_rows.append({
                "Cluster_ID": cid,
                "Sequences": ",".join(seqids),
                "uniq_sequence": ";".join(uniq_seqs)
            })
        can_summary = os.path.join(cluster_dir, "can_cluster_summary.tsv")
        pd.DataFrame(can_rows).to_csv(can_summary, sep="\t", index=False)

        # prune + PastML
        pruned_can = os.path.join(cluster_dir, "can.pruned.nwk")
        filtered_can = os.path.join(cluster_dir, "filtered_can.tsv")
        if pastML :
            try :
                clean_tree_and_format_tsv(combined_newick, out_can_table, pruned_can, filtered_can)
                run_PastML(pruned_can, filtered_can, os.path.join(cluster_dir, "pastml_can"), name="Presence")
                tree_file = os.path.join(cluster_dir, "can.pruned_pastml", "named.tree_can.pruned.nwk")
                render_annotated_tree(tree_file, os.path.join(output_folder, "annotated_tree_can.png"))
            except Exception as e:
                print(f"[WARN] PastML failed in clusters tree for {msa_can}, skipping tree rendering.")
                tree_file = None
        else :
            print("[INFO] PastML cluster is disabled for this run")
            tree_file = None

    # --- 3) Enrich combined species table ---
    combined_df = pd.read_csv(combined_table_tsv, sep="\t", dtype=str)
    combined_df["Cluster_ID_ALT"] = combined_df["Species"].apply(
        lambda s: ",".join(
            df_join_alt.loc[df_join_alt["Species"] == s, "Presence"].unique()
        ) if df_join_alt is not None else "NA"
    )
    combined_df["Cluster_ID_CAN"] = combined_df["Species"].apply(
        lambda s: ",".join(
            df_join_can.loc[df_join_can["Species"] == s, "Presence"].unique()
        ) if df_join_can is not None else "NA"
    )
    enriched_out = os.path.join(cluster_dir, "combined_species_table_enriched.tsv")
    

    combined_df.to_csv(enriched_out, sep="\t", index=False)
    print(f"Enriched combined table saved to: {enriched_out}")

    return enriched_out, alt_summary, can_summary


