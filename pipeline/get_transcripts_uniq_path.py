""" 
Permet de générer une liste de transcrit enregistré sous format texte afin  tout les chemis intéressant de l'ESG
"""
import os
import pandas as pd
import sys
import argparse
import itertools
from Bio import pairwise2
from Bio.pairwise2 import format_alignment
import difflib
import re
from typing import List, Tuple,Optional,Callable
import numpy as np
from typing import Optional, Iterable, Union

def compare_exons(canonical_path, alternative_path):
    canonical_exons = canonical_path.split('/')
    alternative_exons = alternative_path.split('/')
    exclusive_canonical = [exon for exon in canonical_exons if exon not in alternative_exons]
    exclusive_alternative = [exon for exon in alternative_exons if exon not in canonical_exons]
    
    return exclusive_canonical, exclusive_alternative

def compare_genes(canonical_genes, alternative_genes):
    canonical_genes_set = set(canonical_genes.split('/')) if canonical_genes else set()
    alternative_genes_set = set(alternative_genes.split('/')) if alternative_genes else set()
    exclusive_to_canonical = canonical_genes_set - alternative_genes_set
    exclusive_to_alternative = alternative_genes_set - canonical_genes_set
    
    return exclusive_to_canonical, exclusive_to_alternative

def select_genes(exclusive_canonical_genes, exclusive_alternative_genes, gene_name):
    exclusive_canonical_genes = list(exclusive_canonical_genes)
    exclusive_alternative_genes = list(exclusive_alternative_genes)

    # Initialiser les gènes décisifs pour CanonicalPath et AlternativePath
    decisive_canonical_gene = None
    decisive_alternative_gene = None

    # Vérifier si les listes sont vides et gérer le cas
    if not exclusive_canonical_genes and not exclusive_alternative_genes:
        # Les deux listes sont vides, on retourne gene_name pour les deux
        return gene_name, gene_name
    elif not exclusive_canonical_genes:
        # Si exclusive_canonical_genes est vide
        if exclusive_alternative_genes:
            decisive_alternative_gene = next((gene for gene in exclusive_alternative_genes if gene.startswith("ENSG0")),
                                             exclusive_alternative_genes[0])
        else:
            decisive_alternative_gene = gene_name  # Valeur par défaut si même exclusive_alternative_genes est vide
        decisive_canonical_gene = gene_name
    elif not exclusive_alternative_genes:
        # Si exclusive_alternative_genes est vide
        decisive_canonical_gene = next((gene for gene in exclusive_canonical_genes if gene.startswith("ENSG0")),
                                       exclusive_canonical_genes[0])
        decisive_alternative_gene = gene_name
    else:
        # Les deux listes sont non vides
        decisive_canonical_gene = next((gene for gene in exclusive_canonical_genes if gene.startswith("ENSG0")),
                                       exclusive_canonical_genes[0])
        decisive_alternative_gene = next((gene for gene in exclusive_alternative_genes if gene.startswith("ENSG0")),
                                         exclusive_alternative_genes[0])
        
        # Si les deux gènes sont identiques, on choisit un gène différent pour l'Alternative
        if decisive_canonical_gene == decisive_alternative_gene:
            if len(exclusive_alternative_genes) > 1:
                decisive_alternative_gene = exclusive_alternative_genes[0] if decisive_canonical_gene != exclusive_alternative_genes[0] else exclusive_alternative_genes[1]
            else:
                decisive_alternative_gene = gene_name

    return decisive_canonical_gene, decisive_alternative_gene


def best_exon_combination(different_canonical, different_alternative, can_sequence, alt_sequence, s_exon_path, gene_name):

    s_exon_table = pd.read_csv(s_exon_path)
    # Construction du dictionnaire d'exons pour le gène concerné
    s_exon_dict = {
        row['S_exonID']: row['S_exon_Sequence']
        for _, row in s_exon_table.iterrows() if row.get('GeneID') == gene_name
    }
    
    # Fonction pour construire la séquence à partir d'une liste d'exons (l'ordre est conservé)
    build_seq = lambda exons: "".join(s_exon_dict.get(e, "NNNN") for e in exons)
    
    # Fonction de similarité entre deux séquences
    sim = lambda s1, s2: difflib.SequenceMatcher(None, s1, s2).ratio()
    
    # Générer toutes les combinaisons non vides pour chaque liste d'exons.
    # itertools.combinations conserve l'ordre des éléments, ainsi l'ordre des exons reste inchangé.
    cand_can = [list(c) for r in range(1, len(different_canonical) + 1)
                        for c in itertools.combinations(different_canonical, r)]
    cand_alt = [list(c) for r in range(1, len(different_alternative) + 1)
                        for c in itertools.combinations(different_alternative, r)]
    
    best_score = -1
    best_can_final = None
    best_alt_final = None
    
    # Pour chaque paire de combinaisons candidates (mapping "normal")
    for can_candidate in cand_can:
        s1 = build_seq(can_candidate)
        for alt_candidate in cand_alt:
            s2 = build_seq(alt_candidate)
            score = sim(s1, can_sequence) + sim(s2, alt_sequence)
            if score > best_score:
                best_score = score
                best_can_final = can_candidate
                best_alt_final = alt_candidate

    return best_can_final, best_alt_final


def consensus_len(row):
    can = row.get("CanonicalPathConsensus", "")
    alt = row.get("AlternativePathConsensus", "")
    return max(len(can) if pd.notna(can) else 0,
            len(alt) if pd.notna(alt) else 0)



def find_best_alignment(seq, target):
    alignments = pairwise2.align.localms(seq, target, 2, -1, -2, -0.5)
    if not alignments:
        return None, 0
    best = alignments[0]
    score = best[2]
    return best, score


def get_alternative_and_compare(
    path_event: str,
    output_txt: str,
    s_exon_path: str,
    gene_name: str,
    event_type: str,
    row_number: Optional[int] = None,
    can_sequence: Optional[str] = None,
    alt_sequence: Optional[str] = None,
    max_consensus_len: Optional[int] = None,
) -> None:
    """
    Sélectionne une ligne d'événement dans `path_event` selon `event_type`,
    résout la paire CAN/ALT (avec options séquence/longueur), compare les exons/genes,
    puis écrit un récapitulatif dans `output_txt`.

    Hypothèses:
      - Colonnes attendues dans path_event: 
        ['ASE','CanonicalPath','AlternativePath',
         'CanonicalPathGenes','AlternativePathGenes',
         'CanonicalPathConsensus','AlternativePathConsensus']
      - Fonctions externes disponibles:
        find_best_alignment(query, target) -> (alignment_tuple, score)
        compare_exons(canonical_path, alternative_path) -> (list, list)
        best_exon_combination(can_list, alt_list, can_seq, alt_seq, s_exon_path, gene_name) -> (list, list)
        compare_genes(canonical_genes, alternative_genes) -> (list, list)
        select_genes(exclusive_can, exclusive_alt, gene_name) -> (str|None, str|None)
    """

    # ─────────────────────────────────────────────────────────────────────────────
    # Étape 0 — Lecture et validations de base
    # ─────────────────────────────────────────────────────────────────────────────
    df = pd.read_csv(path_event)

    required_cols = {
        "ASE", "CanonicalPath", "AlternativePath",
        "CanonicalPathGenes", "AlternativePathGenes",
        "CanonicalPathConsensus", "AlternativePathConsensus",
    }
    missing = required_cols - set(df.columns)
    if missing:
        with open(output_txt, "w") as f:
            f.write(f"Colonnes manquantes dans {path_event}: {sorted(missing)}\n")
        return

    # Helper local: longueur max des consensus (en retirant les tirets)
    def _consensus_len(row) -> int:
        c = str(row.get("CanonicalPathConsensus", "") or "").replace("-", "")
        a = str(row.get("AlternativePathConsensus", "") or "").replace("-", "")
        return max(len(c), len(a))

    selected = None
    inverted = False  # True <=> swap CAN/ALT en sortie

    # ─────────────────────────────────────────────────────────────────────────────
    # Étape 1 — Sélection de la ligne (selon event_type / row_number / fallback)
    # ─────────────────────────────────────────────────────────────────────────────

    if row_number is None and event_type in ("cassette", "mut_exclusive"):
        # 1A) Filtre des lignes candidates d'après le type d'événement
        if event_type == "cassette":
            pattern = r"insertion|deletion"
        else:  # mut_exclusive
            pattern = r"\balternative\w*\b"

        subset = df[df["ASE"].str.contains(pattern, case=False, na=False)].copy()
        if subset.empty:
            with open(output_txt, "w") as f:
                f.write(f"Aucune ligne ASE ne matche '{pattern}'.\n")
            return

        # 1B) Filtre optionnel: contrainte de longueur (±2 nt autour de max_consensus_len)
        if max_consensus_len is not None:
            subset = subset.copy()
            subset["__ConsensusLength"] = subset.apply(_consensus_len, axis=1)
            short_subset = subset[
                (subset["__ConsensusLength"] <= max_consensus_len + 2) &
                (subset["__ConsensusLength"] >= max_consensus_len - 2)
            ]
            if short_subset.empty:
                with open(output_txt, "w") as f:
                    f.write(f"Aucune ligne ASE avec un consensus ≈ {max_consensus_len} nt.\n")
                return
            subset = short_subset

        # 1C) Sélection guidée par séquence (si can_sequence fournie), sinon premier match
        if can_sequence:
            # On aligne la séquence requête sur les 2 consensuses (CAN/ALT) de chaque ligne
            best_hits = []
            query = str(can_sequence).upper()
            qlen = len(query)

            def _ungapped_len(s: str) -> int:
                return len(s.replace("-", "")) if isinstance(s, str) else 0

            for idx, row in subset.iterrows():
                canon = str(row.get("CanonicalPathConsensus", "") or "").upper()
                alt   = str(row.get("AlternativePathConsensus", "") or "").upper()

                if canon:
                    align_c, score_c = find_best_alignment(query, canon)
                    if align_c is not None:
                        best_hits.append((idx, "Canonical", align_c, float(score_c or 0.0)))

                if alt:
                    align_a, score_a = find_best_alignment(query, alt)
                    if align_a is not None:
                        best_hits.append((idx, "Alternative", align_a, float(score_a or 0.0)))

            if not best_hits:
                with open(output_txt, "w") as f:
                    f.write(f"Aucun alignement trouvé pour '{can_sequence}'.\n")
                return

            # Contrainte de longueur: cible alignée (sans gaps) <= len(query) + 4
            def _tgt_len(hit):
                # hit = (idx, label, (aligned_query, aligned_target), score)
                return _ungapped_len(hit[2][1])

            hits = [h for h in best_hits if _tgt_len(h) <= (qlen + 4)]
            if not hits:
                with open(output_txt, "w") as f:
                    f.write(f"Aucun alignement respectant la longueur (<= {qlen+4}) pour '{can_sequence}'.\n")
                return

            # Tri: score décroissant, puis proximité de longueur, puis longueur
            hits.sort(key=lambda h: (-h[3], abs(_tgt_len(h) - qlen), _tgt_len(h)))
            # Ligne choisie
            selected = subset.loc[hits[0][0]]
            # (Log console utile pour inspection)
            print(f"\n[INFO] Résultats d'alignement pour la séquence : {can_sequence}")
            for idx, label, (al_q, al_t), sc in hits:
                print(f"[MATCH] Ligne {idx} ({label}) | Score: {sc}\nQuery :  {al_q}\nTarget: {al_t}\n")

        else:
            selected = subset.iloc[0]

        # 1D) Détermination du sens (insertion => inverser CAN/ALT)
        inverted = str(selected["ASE"]).lower().startswith("insertion")

        # 1E) Nettoyage éventuel des colonnes temporaires
        if "__ConsensusLength" in subset.columns:
            subset.drop(columns="__ConsensusLength", inplace=True, errors="ignore")

    else:
        # 1F) Sélection par numéro de ligne explicite (logique humaine: 1 = 1re ligne de données)
        if row_number is not None:
            try:
                row_num = int(str(row_number).strip())
            except (TypeError, ValueError):
                with open(output_txt, "w") as f:
                    f.write(
                        f"Numéro de ligne invalide: {row_number}. "
                        "Attendu: entier >= 1 (1 = première ligne de données).\n"
                    )
                return

            idx = row_num - 1
            if idx < 0 or idx >= len(df):
                with open(output_txt, "w") as f:
                    f.write(
                        f"Numéro de ligne {row_number} invalide. "
                        f"Plage valide: 1..{len(df)} (1 = première ligne de données).\n"
                    )
                return
            selected = df.iloc[idx]
            # Keep insertion/deletion orientation consistent even when selecting by explicit row.
            inverted = str(selected.get("ASE", "")).lower().startswith("insertion")

        # 1G) Fallback: chercher une ligne contenant "alternative"
        else:
            alt_pat = r"\balternative\w*\b"
            candidates = df[df["ASE"].str.contains(alt_pat, case=False, na=False)]
            if not candidates.empty and can_sequence and alt_sequence:
                # Tentative de matching par similarité des consensuses
                threshold = 0.8
                for _, row in candidates.iterrows():
                    can_cons = row["CanonicalPathConsensus"]
                    alt_cons = row["AlternativePathConsensus"]
                    sim_nc = difflib.SequenceMatcher(None, can_cons, can_sequence).ratio()
                    sim_na = difflib.SequenceMatcher(None, alt_cons, alt_sequence).ratio()
                    sim_sc = difflib.SequenceMatcher(None, alt_cons, can_sequence).ratio()
                    sim_sa = difflib.SequenceMatcher(None, can_cons, alt_sequence).ratio()
                    if sim_nc >= threshold and sim_na >= threshold:
                        selected, inverted = row, False
                        break
                    if sim_sc >= threshold and sim_sa >= threshold:
                        selected, inverted = row, True
                        break
                else:
                    with open(output_txt, "w") as f:
                        f.write("Aucune correspondance satisfaisante par séquence.\n")
                    return
            elif not candidates.empty:
                selected = candidates.iloc[0]
                inverted = False
            else:
                with open(output_txt, "w") as f:
                    f.write("Aucune ligne « alternative » trouvée dans ASE.\n")
                return

    # ─────────────────────────────────────────────────────────────────────────────
    # Étape 2 — Extraction des chemins CAN/ALT et des listes de gènes
    # ─────────────────────────────────────────────────────────────────────────────
    if inverted:
        canonical_path    = selected["AlternativePath"]
        alternative_path  = selected["CanonicalPath"]
        canonical_genes   = selected.get("AlternativePathGenes", "") or ""
        alternative_genes = selected.get("CanonicalPathGenes", "") or ""
    else:
        canonical_path    = selected["CanonicalPath"]
        alternative_path  = selected["AlternativePath"]
        canonical_genes   = selected.get("CanonicalPathGenes", "") or ""
        alternative_genes = selected.get("AlternativePathGenes", "") or ""

    # ─────────────────────────────────────────────────────────────────────────────
    # Étape 3 — Comparaisons exons & peignage/résolution selon séquences
    # ─────────────────────────────────────────────────────────────────────────────
    different_canonical, different_alternative = compare_exons(canonical_path, alternative_path)

    if can_sequence and alt_sequence:
        different_canonical, different_alternative = best_exon_combination(
            different_canonical, different_alternative,
            can_sequence, alt_sequence,
            s_exon_path, gene_name
        )

    # ─────────────────────────────────────────────────────────────────────────────
    # Étape 4 — Comparaisons de gènes & sélection finale
    # ─────────────────────────────────────────────────────────────────────────────
    exclusive_canonical_genes, exclusive_alternative_genes = compare_genes(
        canonical_genes, alternative_genes
    )
    decisive_canonical_gene, decisive_alternative_gene = select_genes(
        exclusive_canonical_genes, exclusive_alternative_genes, gene_name
    )

    # ─────────────────────────────────────────────────────────────────────────────
    # Étape 5 — Écriture du rapport
    # ─────────────────────────────────────────────────────────────────────────────
    with open(output_txt, "w") as f:
        f.write(f"CanonicalPath: {canonical_path}\n")
        f.write(f"AlternativePath: {alternative_path}\n")
        f.write("\n")
        if different_canonical:
            f.write(f"CAN : {'/'.join(different_canonical)}\n")
        if different_alternative:
            f.write(f"ALT : {'/'.join(different_alternative)}\n")

    print(f"Comparaison terminée, résultats dans {output_txt}")





def find_transcripts_by_paths(path_csv, ases_txt, can_id=None, alt_id=None, event_type=None):

    def _norm_tid(value: str) -> str:
        """Normalize transcript IDs (trim + drop version suffix)."""
        raw = str(value or "").strip()
        if not raw:
            return ""
        return raw.split(".", 1)[0]

    def _cluster_contains(cluster_value: str, transcript_id: str) -> bool:
        """
        True if transcript_id is present in a TranscriptIDCluster string.
        Cluster separators in ThorAxe are usually '/', but we also accept '|', ';', ','.
        """
        target = _norm_tid(transcript_id)
        if not target:
            return False
        parts = [p.strip() for p in re.split(r"[|/;,]", str(cluster_value or "")) if p.strip()]
        return any(_norm_tid(p) == target for p in parts)

    def _pick_transcript_rows(transcript_id: str):
        """
        Select rows for a requested transcript ID.
        Priority:
        1) exact TranscriptIDCluster match
        2) transcript contained in a larger TranscriptIDCluster
        """
        requested = str(transcript_id or "").strip()
        if not requested:
            return df_path.iloc[0:0]

        exact = df_path[
            df_path["TranscriptIDCluster"].astype(str).str.strip() == requested
        ]
        if not exact.empty:
            return exact

        return df_path[
            df_path["TranscriptIDCluster"].apply(
                lambda cluster: _cluster_contains(cluster, requested)
            )
        ]

    df_path = pd.read_csv(path_csv)

    # Track which were explicitly provided by the user
    provided_can = bool(can_id)
    provided_alt = bool(alt_id)
    if provided_can and provided_alt:
        write_can = write_alt = True
    elif provided_can:
        write_can, write_alt = True, False
    elif provided_alt:
        write_can, write_alt = False, True
    else:
        write_can = True
        write_alt = (event_type == "mut_exclusive")

    if can_id and alt_id:
        can_id = str(can_id).strip()
        alt_id = str(alt_id).strip()

        canonical_transcript = _pick_transcript_rows(can_id)
        alternative_transcript = _pick_transcript_rows(alt_id)

        if canonical_transcript.empty:
            raise ValueError(f"Canonical transcript ID '{can_id}' not found in the path table.")
        if alternative_transcript.empty:
            raise ValueError(f"Alternative transcript ID '{alt_id}' not found in the path table.")

        if len(canonical_transcript) > 1:
            print(
                f"[WARN] Several canonical clusters matched '{can_id}' in path table; "
                f"using first row."
            )
        if len(alternative_transcript) > 1:
            print(
                f"[WARN] Several alternative clusters matched '{alt_id}' in path table; "
                f"using first row."
            )

        canonical_row = canonical_transcript.iloc[0]
        alternative_row = alternative_transcript.iloc[0]
        canonical_gene = str(canonical_row["GeneID"]).strip()
        alternative_gene = str(alternative_row["GeneID"]).strip()

        # Store the selected TranscriptIDCluster (possibly larger than requested ENST).
        can_id = str(canonical_row["TranscriptIDCluster"]).strip()
        alt_id = str(alternative_row["TranscriptIDCluster"]).strip()
        with open(ases_txt, 'r') as file:
            lines = file.readlines()
        updated_lines = []
        for line in lines:
            if "CanonicalPathGenes:" in line:
                updated_lines.append(f"CanonicalPathGenes: {canonical_gene}\n")
            elif "AlternativePathGenes:" in line:
                updated_lines.append(f"AlternativePathGenes: {alternative_gene}\n")
            else:
                updated_lines.append(line)

        with open(ases_txt, 'w') as file:
            file.writelines(updated_lines)


    else:
            # Extraction des chemins depuis ases.txt
            canonical_path = None
            alternative_path = None
            with open(ases_txt, 'r') as file:
                for line in file:
                    if line.startswith("CanonicalPath:"):
                        canonical_path = line.split(":")[1].strip()
                    elif line.startswith("AlternativePath:"):
                        alternative_path = line.split(":")[1].strip()

            if not canonical_path or not alternative_path:
                raise ValueError("Erreur : Impossible d'extraire les chemins depuis le fichier ases.txt.")
            canonical_candidates  = df_path[df_path['Path'].str.contains(canonical_path)]
            alternative_candidates = df_path[df_path['Path'].str.contains(alternative_path)]

            def _best_human(candidates, fallback_pool):
                """Return the most conserved human (ENSG) transcript, fallback to any."""
                if candidates.empty:
                    candidates = fallback_pool
                human = candidates[candidates['GeneID'].astype(str).str.startswith('ENSG')]
                pool = human if not human.empty else candidates
                sort_col = next((c for c in ['ConservationSum',
                                             'MinimumTranscriptWeightedConservation',
                                             'MinimumConservation']
                                 if c in pool.columns), None)
                if sort_col:
                    pool = pool.sort_values(sort_col, ascending=False)
                return pool.iloc[0]

            if canonical_candidates.empty:
                print("No exact match found for CanonicalPath; using most conserved human transcript.")
            canonical_transcript = _best_human(canonical_candidates, df_path)

            if alternative_candidates.empty:
                print("No exact match found for AlternativePath; using most conserved human transcript.")
            alternative_transcript = _best_human(alternative_candidates, df_path)

            # Si les deux transcripts choisis sont les mêmes, essayer de sélectionner une alternative différente pour ALT
            if canonical_transcript['TranscriptIDCluster'] == alternative_transcript['TranscriptIDCluster']:
                print("Canonical and alternative transcripts are identical; trying to select an alternative one.")
                available_alternative = alternative_candidates[alternative_candidates['TranscriptIDCluster'] != canonical_transcript['TranscriptIDCluster']]
                if not available_alternative.empty:
                    alternative_transcript = available_alternative.iloc[0]

            canonical_gene = str(canonical_transcript['GeneID']).strip()
            alternative_gene = str(alternative_transcript['GeneID']).strip()
            can_id = canonical_transcript['TranscriptIDCluster']
            alt_id = alternative_transcript['TranscriptIDCluster']


    # Relire les lignes utiles (path, s-exons) et supprimer uniquement les "Gènes exclusifs"
    _keep_prefixes = ("CanonicalPath:", "AlternativePath:", "CAN :", "ALT :")
    _drop_prefixes = ("Gènes exclusifs", "CanonicalPathGenes:", "AlternativePathGenes:",
                      "transcritID_CAN", "transcritID_ALT", "Aucun", "Event rank:")
    with open(ases_txt, 'r') as file:
        existing_lines = file.readlines()
    kept_lines = [l for l in existing_lines
                  if any(l.startswith(p) for p in _keep_prefixes)
                  and not any(l.startswith(p) for p in _drop_prefixes)]

    with open(ases_txt, 'w', encoding="utf-8") as file:
        file.writelines(kept_lines)
        if kept_lines and not kept_lines[-1].endswith("\n\n"):
            file.write("\n")
        if write_can and canonical_gene:
            file.write(f"CanonicalPathGenes: {canonical_gene}\n")
        if write_alt and alternative_gene:
            file.write(f"AlternativePathGenes: {alternative_gene}\n")
        file.write("\n")
        if write_can and can_id:
            file.write(f"transcritID_CAN : {can_id}\n")
        if write_alt and alt_id:
            file.write(f"transcritID_ALT : {alt_id}\n")

    print(f"Les résultats ont été ajoutés et écrits dans {ases_txt}.")

from typing import List, Tuple, Optional
import re
import numpy as np
import pandas as pd

def pick_subexons_exact(
    s_exon_path: str,
    locus: str,                   # ex: "chr9:112330441-112330474"
    species: str,                 # ex: "homo_sapiens"
    *,
    start_col: str = "SubexonCodingStart",     # pour le matching du locus
    end_col: str   = "SubexonCodingEnd",
    rank_col: str  = "S_exon_Rank",
    id_col: str    = "S_exonID",               # ou "SubexonIDCluster"
    transcript_col: str = "TranscriptIDCluster",
    mode: str = "within_subexons",             # "within_subexons" | "exact_pair"
    allow_overlap_fallback: bool = True,       # (par défaut: identique à l'ancien comportement)
    boundary_hug: bool = True,                # NEW: autoriser un léger dépassement si la borne est touchée
    boundary_slack_nt: int = 3,                # NEW: tolérance max (nt) quand boundary_hug=True
    select: str = "all",                       # "all" | "min_len" | "max_overlap" | "edge_hi" | "edge_lo"
    exact_cover: bool = False,                 # True => union des blocs == locus (sans trou)
    strand_filter: Optional[str] = None        # "-", "+", "-1", "1"
) -> Tuple[List[str], List[str]]:
    """
    Sélectionne des sous-exons (S_exonID) correspondant à un locus.
    - Par défaut (boundary_hug=False): comportement identique à l'ancien: 
      inclusion stricte, sinon fallback large sur chevauchement si allow_overlap_fallback=True.
    - boundary_hug=True: si pas de match strict, autorise un dépassement ≤ boundary_slack_nt
      UNIQUEMENT si la borne gauche ou droite est effectivement touchée.

    Returns:
        (transcripts, s_exon_ids)
    """
    # 1) parse locus
    m = re.search(r":\s*([0-9,]+)\s*-\s*([0-9,]+)", locus)
    if not m:
        raise ValueError(f"Bad locus: {locus}")
    q1 = int(m.group(1).replace(",", ""))
    q2 = int(m.group(2).replace(",", ""))
    q_lo, q_hi = (q1, q2) if q1 <= q2 else (q2, q1)

    # 2) read
    df = pd.read_csv(s_exon_path, dtype=str)

    # 3) species filter
    if "Species" in df.columns:
        df = df[df["Species"].astype(str).str.strip().str.lower() == species.strip().lower()].copy()

    # 4) optional strand filter (pour le matching/filtrage initial)
    def _norm_strand(s: str) -> str:
        s = str(s).strip()
        if s in {"-", "-1"}: return "-1"
        if s in {"+", "1"}:  return "1"
        return s

    if strand_filter is not None and "Strand" in df.columns:
        want = "-1" if strand_filter in {"-","-1"} else "1"
        df = df[df["Strand"].map(_norm_strand) == want].copy()

    # 5) colonnes pour le matching du locus
    if {"S_exon_CodingStart","S_exon_CodingEnd"}.issubset(df.columns):
        # On garde start_col/end_col pour le matching, mais on prépare aussi les spans S_exon pour la dédup/ordre
        pass

    # 6) numeric coercion
    numeric_cols = {
        start_col, end_col, rank_col,
        "TranscriptsWithSubexon",
        "S_exon_CodingStart", "S_exon_CodingEnd"
    } & set(df.columns)
    for c in numeric_cols:
        df[c] = pd.to_numeric(
            df[c].astype(str).str.replace("\u00A0","", regex=False).str.replace(" ","", regex=False).str.strip(),
            errors="coerce"
        )
    if start_col not in df.columns or end_col not in df.columns:
        raise KeyError(f"Missing columns: {start_col}/{end_col}")
    df = df.dropna(subset=[start_col, end_col]).copy()

    # 7) coords pour matching (agnostiques à l’orientation)
    df["__match_lo"] = df[[start_col, end_col]].min(axis=1)
    df["__match_hi"] = df[[start_col, end_col]].max(axis=1)

    # Coords pour discrimination (S_exon_* prioritaire si dispo)
    if {"S_exon_CodingStart","S_exon_CodingEnd"}.issubset(df.columns):
        df["__span_lo"] = df[["S_exon_CodingStart","S_exon_CodingEnd"]].min(axis=1)
        df["__span_hi"] = df[["S_exon_CodingStart","S_exon_CodingEnd"]].max(axis=1)
        df["__span_lo"] = df["__span_lo"].fillna(df["__match_lo"])
        df["__span_hi"] = df["__span_hi"].fillna(df["__match_hi"])
    else:
        df["__span_lo"] = df["__match_lo"]
        df["__span_hi"] = df["__match_hi"]

    # --- helpers tolérance ---
    def _ok_span_with_slack(lo: int, hi: int) -> bool:
        """True si inclus strictement OU touche q_lo/q_hi avec dépassement <= boundary_slack_nt."""
        # inclus strict
        if lo >= q_lo and hi <= q_hi:
            return True
        if not boundary_hug:
            return False
        # touche borne gauche et dépassement <= slack
        if lo < q_lo <= hi and (q_lo - lo) <= boundary_slack_nt:
            return True
        # touche borne droite et dépassement <= slack
        if lo <= q_hi < hi and (hi - q_hi) <= boundary_slack_nt:
            return True
        return False

    # 8) matching au locus
    if mode == "exact_pair":
        hits = df[
            ((df[start_col] == q1) & (df[end_col] == q2)) |
            ((df[start_col] == q2) & (df[end_col] == q1))
        ].copy()
    else:
        # (a) strict: entièrement inclus
        strict_hits = df[(df["__match_lo"] >= q_lo) & (df["__match_hi"] <= q_hi)].copy()
        if not strict_hits.empty:
            hits = strict_hits
        else:
            # (b) option : léger dépassement si la borne est touchée
            if boundary_hug:
                left_hug = (
                    (df["__match_lo"] <= q_lo) & (df["__match_hi"] >= q_lo) &
                    ((q_lo - df["__match_lo"]).clip(lower=0) <= boundary_slack_nt)
                )
                right_hug = (
                    (df["__match_lo"] <= q_hi) & (df["__match_hi"] >= q_hi) &
                    ((df["__match_hi"] - q_hi).clip(lower=0) <= boundary_slack_nt)
                )
                hits = df[left_hug | right_hug].copy()
            else:
                hits = df.iloc[0:0].copy()

            # (c) dernier recours : chevauchement large (uniquement si on l'autorise)
            if hits.empty and allow_overlap_fallback:
                hits = df[(df["__match_hi"] >= q_lo) & (df["__match_lo"] <= q_hi)].copy()

    if hits.empty:
        return [], []

    # 9) tri déterministe initial
    if rank_col in hits.columns:
        hits = hits.sort_values([rank_col, "__span_lo", "__span_hi"], na_position="last", kind="mergesort")
    else:
        hits = hits.sort_values(["__span_lo", "__span_hi"], kind="mergesort")

    # 10) support map
    df_support = df.copy()
    if "GeneID" in hits.columns and "GeneID" in df_support.columns:
        gset = set(hits["GeneID"].dropna().astype(str).unique())
        if gset:
            df_support = df_support[df_support["GeneID"].astype(str).isin(gset)]
    if "TranscriptsWithSubexon" in df_support.columns:
        support_map = df_support.groupby(id_col)["TranscriptsWithSubexon"].max().to_dict()
    elif transcript_col in df_support.columns:
        support_map = df_support.groupby(id_col)[transcript_col].nunique().to_dict()
    else:
        support_map = df_support.groupby(id_col).size().to_dict()

    def _support_of_id(x: str) -> float:
        return float(support_map.get(str(x), -1))

    # 11) dédup spans identiques
    keep_idx_same = []
    for (lo, hi), g in hits.groupby(["__span_lo", "__span_hi"], sort=False):
        if len(g) == 1:
            keep_idx_same.append(g.index[0]); continue
        agg = (
            g.assign(__support=g[id_col].astype(str).map(_support_of_id))
             .groupby(id_col, as_index=False)
             .agg(support=("__support","max"),
                  min_rank=(rank_col,"min"),
                  n_rows=(id_col,"size"),
                  n_transcripts=(transcript_col, lambda s: s.astype(str).nunique()
                                 if transcript_col in g.columns else np.nan))
        )
        winner_id = agg.sort_values(["support","min_rank"], ascending=[False, True]).iloc[0][id_col]
        winner_idx = g[g[id_col].astype(str) == str(winner_id)].index[0]
        keep_idx_same.append(winner_idx)
    hits = hits.loc[keep_idx_same].copy()

    # 11.5) re-filtre sécurité: conserver uniquement spans OK avec tolérance si activée
    hits = hits[[ _ok_span_with_slack(int(r["__span_lo"]), int(r["__span_hi"])) for _, r in hits.iterrows() ]].copy()
    if hits.empty:
        return [], []

    # 12) résoudre les chevauchements (set non superposé) avec priorité au support puis au rang
    def _overlap(a_lo, a_hi, b_lo, b_hi) -> bool:
        return not (a_hi < b_lo or b_hi < a_lo)

    hits["__support"] = hits[id_col].astype(str).map(_support_of_id)
    if rank_col in hits.columns:
        cands = hits.sort_values(["__support", rank_col], ascending=[False, True], kind="mergesort").copy()
    else:
        cands = hits.sort_values(["__support"], ascending=[False], kind="mergesort").copy()

    chosen_idx = []; chosen_spans = []
    for idx, r in cands.iterrows():
        lo, hi = int(r["__span_lo"]), int(r["__span_hi"])
        # on skippe toute candidate qui ne respecte pas la tolérance définie
        if not _ok_span_with_slack(lo, hi):
            continue
        conflict_pos = None
        for k, (clo, chi) in enumerate(chosen_spans):
            if _overlap(lo, hi, clo, chi):
                conflict_pos = k; break
        if conflict_pos is None:
            chosen_idx.append(idx); chosen_spans.append((lo, hi)); continue
        # arbitrage par support puis rang
        j = chosen_idx[conflict_pos]; r_old = hits.loc[j]
        sup, sup_old = r["__support"], r_old["__support"]
        better = (sup > sup_old)
        if not better and sup == sup_old:
            rn = r.get(rank_col, np.inf); ro = r_old.get(rank_col, np.inf)
            try: better = float(rn) < float(ro)
            except Exception: better = False
        if better:
            chosen_idx[conflict_pos] = idx; chosen_spans[conflict_pos] = (lo, hi)

    hits = hits.loc[chosen_idx].copy()
    if hits.empty:
        return [], []

    # 13) exact cover option (sur spans)
    if exact_cover:
        if hits["__span_lo"].min() != q_lo or hits["__span_hi"].max() != q_hi:
            return [], []
        loL = hits["__span_lo"].to_list(); hiL = hits["__span_hi"].to_list()
        if any(loL[i] > hiL[i-1] + 1 for i in range(1, len(hits))):
            return [], []

    # 14) ordre final selon le brin
    strand_for_order = None
    if strand_filter is not None:
        strand_for_order = "-1" if strand_filter in {"-","-1"} else "1"
    elif "Strand" in hits.columns and not hits["Strand"].isna().all():
        vals = hits["Strand"].map(_norm_strand)
        counts = vals.value_counts()
        if not counts.empty:
            strand_for_order = counts.idxmax()

    if strand_for_order == "-1":
        hits = hits.sort_values(["__span_hi","__span_lo"], ascending=[False, False], kind="mergesort")
    else:
        hits = hits.sort_values(["__span_lo","__span_hi"], ascending=[True, True], kind="mergesort")

    # 15) select one if requested
    if select != "all":
        if select == "min_len":
            L = hits["__span_hi"] - hits["__span_lo"] + 1
            hits = hits.loc[[L.idxmin()]].copy()
        elif select == "max_overlap":
            ov = (hits["__span_hi"].clip(upper=q_hi) - hits["__span_lo"].clip(lower=q_lo) + 1).clip(lower=0)
            hits = hits.loc[[ov.idxmax()]].copy()
        elif select == "edge_hi":
            d = (q_hi - hits["__span_hi"]).abs()
            hits = hits.loc[[d.idxmin()]].copy()
        elif select == "edge_lo":
            d = (hits["__span_lo"] - q_lo).abs()
            hits = hits.loc[[d.idxmin()]].copy()
        else:
            raise ValueError(f"Unknown select='{select}'")

    # 16) IDs retenus (dans l’ordre trié ci-dessus)
    if id_col not in hits.columns:
        raise KeyError(f"Missing column: {id_col}")

    s_exon_ids: List[str] = []
    seen_ids = set()
    for x in hits[id_col].astype(str):
        if x and x not in seen_ids:
            seen_ids.add(x)
            s_exon_ids.append(x)

    # 17) Transcripts contenant tous les s_exons (fallback: au moins un)
    transcripts: List[str] = []
    if transcript_col in df_support.columns and s_exon_ids:
        target = set(map(str, s_exon_ids))
        sub = df_support[df_support[id_col].astype(str).isin(target)][[transcript_col, id_col]].dropna()
        by_t = sub.groupby(transcript_col)[id_col].apply(lambda s: set(map(str, s)))
        transcripts_all = [t for t, ids in by_t.items() if target.issubset(ids)]
        if transcripts_all:
            transcripts = transcripts_all
        else:
            transcripts = list(by_t.index.astype(str))
    elif transcript_col in hits.columns:
        seen_t = set()
        for cell in hits[transcript_col].dropna().astype(str):
            cell = cell.strip()
            if cell and cell not in seen_t:
                seen_t.add(cell)
                transcripts.append(cell)

    return transcripts, s_exon_ids


def partition_genes_by_s_exons(
    s_exon_path: str,
    exon_ids: List[str],
    species: Optional[str] = None,   # optionnel : filtre d'espèce si colonne "Species" existe
) -> Tuple[List[str], List[str]]:
    """
    Retourne deux listes de gènes à partir de la table s_exon :
      1) genes_with_all  : gènes qui contiennent **tous** les S_exonID demandés
      2) genes_without   : gènes présents dans la table (éventuellement filtrée par espèce)
                           mais qui **ne** contiennent **pas tous** ces S_exonID.

    Args:
        s_exon_path: chemin du CSV s_exon
        exon_ids   : liste de S_exonID cibles
        species    : (optionnel) nom d'espèce pour filtrer, si la colonne "Species" existe

    Returns:
        (genes_with_all, genes_without)
    """
    target = {x.strip() for x in exon_ids if str(x).strip()}
    if not target:
        raise ValueError("exon_ids est vide.")

    df = pd.read_csv(s_exon_path, dtype=str)
    if not {"GeneID", "S_exonID"}.issubset(df.columns):
        raise ValueError("Colonnes requises manquantes: 'GeneID', 'S_exonID'.")

    # filtre espèce si demandé et colonne présente
    if species and "Species" in df.columns:
        df = df[df["Species"].astype(str).str.strip().str.lower() == species.strip().lower()]

    # pour chaque gène, ensemble des S_exonID observés
    by_gene = (
        df[["GeneID", "S_exonID"]]
        .dropna()
        .groupby("GeneID")["S_exonID"]
        .apply(lambda s: set(x.strip() for x in s.astype(str)))
    )

    genes_with_all = sorted([g for g, s in by_gene.items() if target.issubset(s)])
    genes_without  = sorted([g for g in by_gene.index if g not in genes_with_all])

    return genes_with_all, genes_without
    


def prefer_transcript_carrying_all(
    s_exon_path: str,
    species: str,
    exon_ids: List[str],
    transcripts: List[str],
) -> List[str]:
    """Rattrape le repli de pick_subexons_exact (etape 17).

    Cette fonction cherche les transcrits portant TOUS les s-exons du locus, mais
    seulement parmi les lignes retenues par la fenetre du locus. Quand aucun n'y
    satisfait, elle se replie sur des transcrits qui n'en portent qu'une PARTIE.
    Alignement_ESG lit ensuite les coordonnees du transcrit retenu et plantait sur
    les s-exons qu'il ne porte pas.

    On regarde donc la table COMPLETE de l'espece : si un autre transcrit du meme
    gene porte l'ensemble des s-exons, on le met en tete. Sinon on ne touche a rien.

    Volontairement conservateur : si `transcripts` contient deja un transcrit
    complet, la liste est renvoyee telle quelle, donc aucun run existant n'est
    deplace par ce correctif.
    """
    if not exon_ids or not transcripts:
        return transcripts
    target = set(map(str, exon_ids))
    try:
        df = pd.read_csv(s_exon_path, usecols=["Species", "TranscriptIDCluster", "S_exonID"])
    except (OSError, ValueError, KeyError):
        return transcripts
    df = df[df["Species"].astype(str) == str(species)]
    if df.empty:
        return transcripts
    par_transcrit = (df.groupby("TranscriptIDCluster")["S_exonID"]
                       .apply(lambda s: set(map(str, s))))
    deja = [t for t in transcripts if target.issubset(par_transcrit.get(t, set()))]
    if deja:
        return transcripts
    complets = [str(t) for t, ids in par_transcrit.items() if target.issubset(ids)]
    if not complets:
        return transcripts
    print("[INFO] transcript(s) %s carry only part of %s; preferring %s, which carries all"
          % ("|".join(map(str, transcripts)), "/".join(sorted(target)), "|".join(complets)))
    return complets + [t for t in transcripts if str(t) not in set(complets)]


def write_min_ases(
        event_path: str,
    output_txt: str,
    can_exons: List[str],
    genes_excl_can: List[str],
    genes_excl_alt: List[str],
    transcripts_can: List[str],
    alt_exons: Optional[List[str]] = None,
    transcripts_alt: Optional[List[str]] = None,

) -> None:
    """
    Écrit un fichier ases.txt avec uniquement les champs utilisés par le MSA input :
      CanonicalPathGenes: <gènes CAN, séparés par '/'>  (si présents)
      AlternativePathGenes: <gènes ALT, séparés par '/'>  (si présents)

      transcritID_CAN : <transcrit(s) CAN>  (si présents)
      transcritID_ALT : <transcrit(s) ALT>  (si présents)
    """
    def join_slash(xs: Optional[List[str]]) -> str:
        return "/".join(str(x) for x in xs) if xs else ""

    def join_transcripts(xs: Optional[List[str]]) -> str:
        return " | ".join(str(x) for x in xs) if xs else ""

    with open(output_txt, "w", encoding="utf-8") as f:
        if genes_excl_can:
            f.write("CanonicalPathGenes: " + join_slash(genes_excl_can) + "\n")
        if genes_excl_alt:
            f.write("AlternativePathGenes: " + join_slash(genes_excl_alt) + "\n")
        if genes_excl_can or genes_excl_alt:
            f.write("\n")
        if can_exons:
            f.write("CAN : " + join_slash(can_exons) + "\n")
        if alt_exons:
            f.write("ALT : " + join_slash(alt_exons) + "\n")
        if can_exons or alt_exons:
            f.write("\n")
        if transcripts_can:
            f.write("transcritID_CAN : " + join_transcripts(transcripts_can) + "\n")
        if transcripts_alt:
            f.write("transcritID_ALT : " + join_transcripts(transcripts_alt) + "\n")


import pandas as pd
from typing import Optional, Iterable, Union
def event_rank_in_ases_table(
    path_event: str,
    exon_event: Union[str, Iterable]
) -> Optional[str]:
    """
    Renvoie :
      - Cas 1 (exact match)    : "<rank>/<total>"
      - Cas 2 (fallback match) : "<rank>/<total> in <event_exons>"
      - Aucun match            : None

    `exon_event` peut être :
      - "3_457/3_458"
      - "3_457"
      - "1 in 3_457/3_458"  (sera normalisé en "3_457/3_458")
      - ["3_457", "3_458"]
      - [["3_457", "3_458"], ...] (imbriqué)
      - etc.
    """

    df_event = pd.read_csv(path_event)
    total = len(df_event)

    # ---------- Normalisation de exon_event -> set d'exons ----------
    def _add_to_set(val, acc: set[str]) -> None:
        """Ajoute proprement un élément (str / iterable / autre) au set acc."""
        if isinstance(val, str):
            # Si ça vient d'un précédent "X in a/b/c", on ne garde que la partie après " in "
            if " in " in val:
                val = val.split(" in ", 1)[1]
            for part in val.split("/"):
                part = part.strip()
                if part:
                    acc.add(part)
        elif isinstance(val, Iterable):
            for sub in val:
                _add_to_set(sub, acc)
        else:
            # fallback: on convertit en str et on réutilise la logique ci-dessus
            _add_to_set(str(val), acc)

    query_exons: set[str] = set()
    _add_to_set(exon_event, query_exons)

    fallback_rank: Optional[int] = None
    fallback_event_exons: Optional[set[str]] = None

    # ---------- Parcours du CSV ----------
    for index, row in df_event.iterrows():
        ase_str = str(row["ASE"]).lower()

        can_path_str = str(row.get("CanonicalPath", ""))
        alt_path_str = str(row.get("AlternativePath", ""))

        can_exons = {
            e.strip()
            for e in can_path_str.split("/")
            if e and e.lower() != "nan"
        }
        alt_exons = {
            e.strip()
            for e in alt_path_str.split("/")
            if e and e.lower() != "nan"
        }

        # exons de l'événement (différence)
        if "insertion" in ase_str:
            event_exons = alt_exons - can_exons
        elif "deletion" in ase_str:
            event_exons = can_exons - alt_exons
        else:
            continue

        rank = index + 1  # 1-based sans header

        # ---- Cas 1 : match exact ----
        if event_exons == query_exons:
            return f"{rank}/{total}"

        # ---- Cas 2 : fallback (au moins un overlap) ----
        if fallback_rank is None and query_exons and (query_exons & event_exons):
            fallback_rank = rank
            fallback_event_exons = event_exons

    # ---- Retour fallback si trouvé ----
    if fallback_rank is not None and fallback_event_exons:
        event_str = "/".join(sorted(fallback_event_exons))
        return f"{fallback_rank}/{total} in {event_str}"

    return None

def main():
    # Configuration des arguments
    parser = argparse.ArgumentParser(description="Process thoraxe data and find transcripts.")
    parser.add_argument("input_dir", help="Path to the input directory containing thoraxe files.")
    parser.add_argument("output_dir", help="Path to the output directory.")
    parser.add_argument("gene_name", help="Gene name for processing.")
    parser.add_argument("event_type", help="event type (mut_exclusive or cassette)", default=None)
    parser.add_argument(
        "--event",
        help="Optional: 1-based row number in thoraxe/ases_table.csv (1 = first data row).",
        default=None,
    )
    parser.add_argument("--can_id", help="Optional: Canonical transcript ID.", default=None)
    parser.add_argument("--can_sequence", help="Optional: Canonical sequence exon.", default=None)
    parser.add_argument("--alt_id", help="Optional: Alternative transcript ID.", default=None)
    parser.add_argument("--alt_sequence", help="Optional: Alternative sequence exon.", default=None)
    parser.add_argument("--path_table", help="Path to the path_table.csv file.", default=None)
    parser.add_argument("--len_max_consensus", type=int, help="Optional: Maximum length of consensus sequences.", default=None)
    parser.add_argument("--locus", type = str, help="Optional: Locus information.", default=None)
    parser.add_argument("--species_locus", type = str, help="Optional: Species locus information.", default=None)
    



    # Parse les arguments
    args = parser.parse_args()

    # Définir les chemins des fichiers
    path_event = f"{args.input_dir}/thoraxe/ases_table.csv"
    path_path = f"{args.input_dir}/thoraxe/path_table.csv"
    s_exon_path  = f"{args.input_dir}/thoraxe/s_exon_table.csv"
    output_txt = f"{args.output_dir}/ases.txt"
    max_consensus_len = args.len_max_consensus if args.len_max_consensus is not None else None


    if args.locus :
        if args.species_locus is None:
            args.species_locus = "homo_sapiens"
        transcript_ids, exon_ids = pick_subexons_exact(s_exon_path, args.locus, args.species_locus)
        transcript_ids = prefer_transcript_carrying_all(
            s_exon_path, args.species_locus, exon_ids, transcript_ids)
        if not exon_ids:
            error_path = os.path.join(args.output_dir, "error.txt")
            os.makedirs(args.output_dir, exist_ok=True)
            with open(error_path, "w") as _f:
                _f.write(f"Event not found in thoraxe s_exon_table for locus {args.locus}\n")
            print(f"[ERROR] No s_exon found for locus {args.locus} — stopping.")
            sys.exit(1)
        try:
            genes_with_all, genes_without = partition_genes_by_s_exons(s_exon_path, exon_ids)
        except ValueError as e:
            error_path = os.path.join(args.output_dir, "error.txt")
            os.makedirs(args.output_dir, exist_ok=True)
            with open(error_path, "w") as _f:
                _f.write(f"Event not enough conserved ({e})\n")
            print(f"[ERROR] partition_genes_by_s_exons failed: {e} — stopping.")
            sys.exit(1)
        write_min_ases(path_event, output_txt, exon_ids, genes_with_all, genes_without, transcript_ids)



        



    else : 
        get_alternative_and_compare(path_event, output_txt,s_exon_path, args.gene_name, args.event_type, args.event, args.can_sequence , args.alt_sequence, max_consensus_len=max_consensus_len)
        find_transcripts_by_paths(path_path, output_txt, args.can_id, args.alt_id, event_type=args.event_type)





if __name__ == "__main__":
    main()
