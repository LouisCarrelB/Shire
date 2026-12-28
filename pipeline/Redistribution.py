#!/usr/bin/env python3
from Bio import AlignIO
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import numpy as np
import math
import matplotlib.pyplot as plt
import pandas as pd
from scipy.special import rel_entr
from Bio.Align import MultipleSeqAlignment
import os
import subprocess
import hashlib
from io import StringIO
import sys 
import re 
import numpy as np
from scipy.special import rel_entr
from Bio import Align
from tqdm import tqdm 
from collections import Counter
from pathlib import Path
from Bio import pairwise2
from Bio.Align import substitution_matrices

# BLOSUM62 en dict {(a, b): score}. Bio.SubsMat, l'API historique, est retiree
# depuis Biopython 1.80 ; substitution_matrices rend la meme matrice (verifie :
# 276 paires, zero desaccord, diagonale identique).
_BLOSUM62_MATRIX = substitution_matrices.load("BLOSUM62")
blosum62 = {(a, b): _BLOSUM62_MATRIX[a, b]
            for a in _BLOSUM62_MATRIX.alphabet
            for b in _BLOSUM62_MATRIX.alphabet}
import tempfile
import shutil 
from Bio import SeqIO
import argparse
from Bio import pairwise2
from Bio.pairwise2 import format_alignment
from Bio import AlignIO, Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from itertools import zip_longest



def calculate_presence_matrix(alignment, position_weights):
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY-X'  # Liste des 20 acides aminés standards
    num_positions = len(alignment[0].seq)  # Longueur de la première séquence, suppose que toutes ont la même longueur
    presence_matrix = np.zeros((len(amino_acids), num_positions))

    # Calculer le ratio de présence pour chaque acide aminé à chaque position
    for pos in range(num_positions):
        column = [record.seq[pos] for record in alignment if record.seq[pos] in amino_acids]
        total_aas = len(column)

        if total_aas > 0:  # Éviter la division par zéro
            aa_counts = {aa: column.count(aa) for aa in amino_acids}
            for i, aa in enumerate(amino_acids):
                presence_matrix[i, pos] = aa_counts[aa] / total_aas
                # Appliquer un poids spécifique si la position est jugée importante
                if pos in position_weights:
                    presence_matrix[i, pos] *=  position_weights[pos]
                else:
                    presence_matrix[i, pos] *= 1  # Si aucune information de poids, multiplier par 1 (ne change rien)

    return presence_matrix

def calculate_e_value(score, query_length, database_length):
    """
    Calculate the E-value between two sequences.
    
    Args:
    - score: The alignment score between the two sequences.
    - query_length: The length of the query sequence.
    - database_length: The length of the database sequence.
    
    Returns:
    - e_value: The calculated E-value.
    """
    K = 0.041 # K-value, empirically determined for protein sequences
    lambda_value = 0.317 # Lambda value, empirically determined for protein sequences

    # Calculate the raw E-value
    e_value = K * query_length * database_length * math.exp(-lambda_value * score)

    return e_value




def _identity_percentage_aligned(seq1, seq2):
    """Calcule rapidement le % d'identité (insensible à la casse) pour deux séquences déjà alignées."""
    s1 = str(seq1).upper()
    s2 = str(seq2).upper()
    matches = 0
    total = 0
    for c1, c2 in zip_longest(s1, s2, fillvalue='-'):
        total += 1
        if c1 == c2:
            matches += 1
    if total == 0:
        return 0.0
    return (matches / total) * 100


def compute_e_value_for_Ensembl(sequence,sequences_msa) : 
    "compare the sequence with all the sequence of the sequences_msa and return the bigger e-value"
    e_values = []
    for seq_record in sequences_msa:
        if seq_record.id.startswith("ENS") or seq_record.id.startswith("Wb"):
            identity_percentage = _identity_percentage_aligned(seq_record.seq, sequence)
            e_val = calculate_e_value(identity_percentage, len(seq_record.seq), len(sequences_msa))
            e_values.append(e_val)
    if e_values:
        return min(e_values)


def cons_hmm(hmm_file, msa_seed, minl=0.3, minu=0.8, seed=None):
    """
    Génère une séquence consensus à partir d'un fichier HMM en utilisant hmmemit.
    La séquence sera retournée en majuscules, avec les résidus faiblement conservés supprimés.
    Si la commande échoue ou que le consensus obtenu est vide, la fonction utilise consensus_from_msa
    avec le MSA fourni par msa_seed comme solution de repli.

    Args:
        hmm_file (str): Chemin vers le fichier HMM.
        msa_seed (str): Chemin vers le fichier MSA servant de fallback.
        minl (float): Seuil pour les résidus faiblement conservés (en dessous de ce seuil, ils sont supprimés).
        minu (float): Seuil pour les résidus fortement conservés (au-dessus de ce seuil, ils sont en majuscules).
        seed (int): Graine pour les simulations aléatoires (None pour un seed aléatoire).

    Returns:
        str: Séquence consensus en majuscules.
    """
    # Construire la commande hmmemit
    cmd = f"hmmemit -C --minl {minl} --minu {minu}"
    if seed is not None:
        cmd += f" --seed {seed}"
    cmd += f" {hmm_file}"
    
    try:
        # Exécuter la commande
        result = subprocess.check_output(cmd, shell=True, text=True)
        print("Résultat brut de hmmemit :\n", result)
        # Extraire la séquence consensus
        lines = result.splitlines()
        consensus_sequence = "".join(line.strip() for line in lines if not line.startswith(">"))
        filtered_consensus = consensus_sequence.replace('x', '').upper()
        if not filtered_consensus:
            raise ValueError("Consensus vide")
        return filtered_consensus
    except Exception as e:
        print(f"Erreur lors de l'exécution de hmmemit : {e}")
        print("Utilisation de consensus_from_msa comme solution de repli avec msa_seed :", msa_seed)
        try:
            fallback_consensus = consensus_from_msa(msa_seed)
            print("Consensus généré par consensus_from_msa :", fallback_consensus)
            return fallback_consensus
        except Exception as e2:
            raise RuntimeError(f"Échec du fallback consensus_from_msa : {e2}")





def calculate_sequence_score(sequence, presence_matrix, amino_acids='ACDEFGHIKLMNPQRSTVWY-X',test= False):
    score = 0
    for pos, aa in enumerate(sequence):
        if aa in amino_acids:
            aa_index = amino_acids.index(aa)
            score += presence_matrix[aa_index, pos]
            if test:
                print(f"Position {pos}, AA: {aa}, Score: {score}")
    return score

def calculate_entropy(acid_set, total_count):
    entropy = 0
    for acid in acid_set:
        p = acid_set[acid] / total_count
        entropy -= p * np.log2(p)
    return entropy



def align_sequence_with_hmmalign(sequence_record, hmm_file, output_dir, keep_temp=False):
    """
    Aligne une séquence avec un HMM donné via hmmalign et retourne la séquence alignée.

    Args:
        sequence_record (SeqRecord): Séquence à aligner.
        hmm_file (str): Chemin vers le fichier HMM.
        output_dir (str): Dossier temporaire.
        keep_temp (bool): Si True, conserve les fichiers intermédiaires.

    Returns:
        str: Séquence alignée (avec gaps) ou None si erreur.
    """


    os.makedirs(output_dir, exist_ok=True)
    temp_dir = os.path.join(output_dir, "temp_hmmalign")
    os.makedirs(temp_dir, exist_ok=True)

    fasta_path = os.path.join(temp_dir, "tmp_seq.fasta")
    aln_path = os.path.join(temp_dir, "tmp_aligned.sto")

    # Sauver la séquence au format FASTA
    with open(fasta_path, "w") as f:
        f.write(f">{sequence_record.id}\n{str(sequence_record.seq)}\n")

    # Exécuter hmmalign
    cmd = f"hmmalign -o {aln_path} {hmm_file} {fasta_path}"
    try:
        subprocess.run(cmd, shell=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except subprocess.CalledProcessError as e:
        print(f"[!] hmmalign failed for {sequence_record.id}: {e}")
        return None

    # Lire l'alignement Stockholm
    try:
        alignment = AlignIO.read(aln_path, "stockholm")
        aligned_seq = str(alignment[0].seq)
    except Exception as e:
        print(f"[!] Failed to parse alignment for {sequence_record.id}: {e}")
        aligned_seq = None

    if not keep_temp:
        for file in [fasta_path, aln_path]:
            if os.path.exists(file):
                os.remove(file)

    return aligned_seq

def take_out_dupli(can,alt):
    """ Prends 2 MSAs et si jamais une IDentique est trouvée dans les deux, on rend can + alt.
    aussi l'id on regarde ce qui est avant .1 .2 .3 etc parfois que parfois les IDs sont dupliqués au sein d'un même MSA"""
    can_ids = set()
    alt_ids = set()
    
    for record in can:
        # On prend l'id avant le premier point
        record_id = record.id.split('.')[0]
        can_ids.add(record_id)
    
    for record in alt:
        # On prend l'id avant le premier point
        record_id = record.id.split('.')[0]
        alt_ids.add(record_id)
    
    # Trouver les IDs dupliqués
    common_ids = can_ids.intersection(alt_ids)
    
    # Filtrer les MSAs pour ne garder que les séquences avec des IDs dupliqués
    filtered_can = [record for record in can if record.id.split('.')[0] in common_ids]
    filtered_alt = [record for record in alt if record.id.split('.')[0] in common_ids]
    
    return filtered_can + filtered_alt




# Valeurs de repli quand ce script est appele seul. Dans le pipeline elles ne
# servent jamais : Shire_main.nf passe les cinq seuils explicitement, et c'est
# pipeline/nextflow_shire.config qui les fixe. Les garder ici en un seul
# endroit evite qu'une copie derive de l'autre.
VOTE_DEFAULTS = {
    "assign": "vote",
    "kl_thr": 2.0,
    "floor": 0.2,
    "mincov": 0.9,
    "min_agree": 2,
    "agree_frac": 0.65,
    "treshold_softmax": 0.7,
}


def redistribution(can, alt, seed_can, seed_alt, output_dir,
                   treshold_softmax=VOTE_DEFAULTS["treshold_softmax"],
                   assign=VOTE_DEFAULTS["assign"],
                   vote_kl_thr=VOTE_DEFAULTS["kl_thr"],
                   vote_floor=VOTE_DEFAULTS["floor"],
                   vote_mincov=VOTE_DEFAULTS["mincov"],
                   vote_min_agree=VOTE_DEFAULTS["min_agree"],
                   vote_agree_frac=VOTE_DEFAULTS["agree_frac"]):
    """Assigne chaque sequence du pool a CAN ou ALT.

    assign="vote" (defaut) : VOTE par colonne sur les colonnes discriminantes
      D = {i : poids KL > vote_kl_thr}. Une colonne vote pour une classe si le
      residu porte par la sequence y est assez frequent dans cette classe
      (>= vote_floor) ; elle compte comme lue si c'est vrai d'au moins une des
      deux. Une sequence est assignee si elle lit au moins vote_mincov de D ET
      si l'ecart des voix atteint delta = min(|D|, max(vote_min_agree,
      round(vote_agree_frac*|D|))). Sinon undecided.
      DEFAUTS = REGLAGE STRINGENT, mexlib.SETTINGS["stringent"] :
      kl_thr 2.0 / floor 0.2 / mincov 0.9 / agree_frac 0.65. Les mesures
      citees plus bas ont ete faites au relache (mincov 0.5, agree_frac 0.5,
      delta 4) : elles restent valables comme justification de la REGLE
      d'exclusivite, elles ne decrivent pas le reglage par defaut actuel.
      Le couplage "agree_frac >= 0.5" documente plus bas est respecte :
      a |D|=8, round(0.65*8) = 5 >= 4.
      DEFAUT CONNU, NON CORRIGE : la couverture exigee vaut de fait
      ceil(mincov*|D|), donc "mincov 0.9" tolere une colonne illisible a
      |D|=10 et zero a |D|=9. A 0.9 ce defaut est ACTIF et rend la contrainte
      inegale entre paralogues (voir MEX_HANDOFF.md section 3).
      REGLE D'EXCLUSIVITE : un residu ne vote pour une classe que s'il est
      au-dessus de vote_floor dans cette classe ET en dessous dans l'autre.
      Present de facon notable des deux cotes, meme a des frequences tres
      inegales, il n'est pas une preuve d'appartenance et n'influence pas le
      vote. Sans cette regle, "fc > fa" faisait voter la classe la MOINS
      VARIABLE -- un residu a 1.00 chez CAN et 0.75 chez ALT votait CAN alors
      qu'il est commun aux deux, et il etait porte par 75.8% du pool, donnant
      un +1 CAN quasi gratuit a toute sequence.
      La regle n'introduit AUCUN parametre : elle reutilise vote_floor, de
      facon symetrique sur les deux classes. Les deux garde-fous qu'elle
      remplace (un rapport minimal entre frequences, et une comparaison de
      prevalence dans le pool) sont supprimes : ils etaient non identifies et
      dependaient de la composition du pool.
      Mesure sur les 3 paralogues JNK, critere = contradictions
      inter-paralogues (non circulaire), a mincov=0.5 :
        regle "fc > fa"        : 18.9% du pool decide, 26.63% d'erreur
        exclusivite, af=0.3    : 11.6%, 11.03%
        exclusivite, af=0.5    :  3.1%,  0.00%, accord motifs 100.0%
      La variante plus stricte "absent au sens strict (f == 0 en face)" donne
      1.7% a 0.00% : elle est DOMINEE a af=0.5. Elle differe sur 4 residus
      seulement (JNK1 col12 L, JNK2 col21 L, JNK3 col5 I et col16 V), bloques
      par 1 a 3 seeds sur 100-200 en face -- donc par de la contamination de
      seed, pas par un etat partage.
      COUPLAGE A NE PAS DEFAIRE : ces 4 residus sont portes par 38 a 57% du
      pool et votent TOUS pour la meme lignee. vote_agree_frac=0.5 est donc
      requis (delta >= 4 colonnes sur 8) : a 0.3 une seule de ces voix groupees
      suffit a trancher et l'erreur passe de 4.53% a 9.77%.
      Voix quasi gratuites restantes (residu porte par plus de 40% du pool,
      somme par lignee, sous exclusivite) : JNK1 1.77 A / 1.42 B -> 0.54 A /
      0.00 B ; JNK3 0.55 A / 1.90 B -> 0.55 A / 0.00 B. Le residu restant est
      le meme dans les trois gENES (colonne 18, G, exclusif du cote A dans les
      trois seeds, 54% du pool). Le retirer ne provoque AUCUNE inversion
      d'etiquette (0 sur 6 conditions, 3 gENES x af 0.3 et 0.5) : il ne deplace
      que la frontiere decide/undecided, donc une voix isolee ne peut pas
      produire une etiquette fausse.
    assign="softmax" : ancien comportement, softmax des scores KL-ponderes au
      seuil treshold_softmax. Conserve pour comparaison.
    """
    seed_can = list(AlignIO.read(seed_can, "fasta"))
    seed_alt = list(AlignIO.read(seed_alt, "fasta"))
    can = list(SeqIO.parse(can, "fasta"))
    alt = list(SeqIO.parse(alt, "fasta"))



    # Calculer les positions importantes spécifiques à chaque MSA à chaque itération
    special_positions = find_important_positions_with_weights(seed_can, seed_alt,output_dir)
    print("Important positions found:", special_positions)
    # Calculer les matrices de présence pour chaque MSA
    presence_matrix_can = calculate_presence_matrix(seed_can, special_positions)
    presence_matrix_alt = calculate_presence_matrix(seed_alt, special_positions)

    new_can = []
    new_alt= []
    undecided = []

    new_can = seed_can.copy()
    new_alt = seed_alt.copy()
    
    #unified  = take_out_dupli(can,alt)

    # Les SEEDS n'entrent pas dans le vote. Ils definissent les classes : ils
    # construisent les profils KL et les HMM, et ils sont verses directement dans
    # new_can / new_alt ci-dessus. Le pool les contient aussi, a l'identique
    # (verifie : 214/214 et 193/193 sur JNK1), donc les laisser ici les ferait
    # entrer DEUX fois et les soumettrait a un vote qui peut les recaler -- 5.4 %
    # d'entre eux s'abstiennent au reglage stringent.
    #
    # Une PROTEINE = UN VOTE. Les enregistrements redondants d'un meme
    # identifiant sont resolus APRES le vote, par _resoudre_doublons() : s'ils
    # s'accordent on garde le plus long, s'ils se contredisent on les envoie en
    # undecided avec la raison. On ne peut pas trancher avant, puisque la
    # decision depend precisement du vote.
    unified = [r for r in can + alt if not est_seed(r)]

    random = False
    
    if random :
        # new_can and new_alt are randomly distributed, undecided is empty 
        for sequence in unified:
            sequence.seq = sequence.seq.upper()
            if np.random.rand() < 0.5:
                new_can.append(sequence)
            else:
                new_alt.append(sequence)
        print("Random distribution complete.")
        return new_can, new_alt, undecided



    if assign == "vote":
        # Frequences par colonne de chaque seed, sur les colonnes discriminantes.
        Dcols = sorted(c for c, w in special_positions.items() if w > vote_kl_thr)
        # calculate_aa_distribution renvoie une LISTE indexee sur l'alphabet
        # 'ACDEFGHIKLMNPQRSTVWY-' : on la reindexe par residu pour le vote.
        _AAG = 'ACDEFGHIKLMNPQRSTVWY-'
        _as_dict = lambda col: dict(zip(_AAG, calculate_aa_distribution(col)))
        FC = {c: _as_dict([r.seq[c] for r in seed_can]) for c in Dcols}
        FA = {c: _as_dict([r.seq[c] for r in seed_alt]) for c in Dcols}
        delta = (min(len(Dcols), max(vote_min_agree, int(round(vote_agree_frac * len(Dcols)))))
                 if Dcols else 0)
        print(f"[VOTE] |D|={len(Dcols)} colonnes {Dcols} | delta={delta} | "
              f"floor={vote_floor} mincov={vote_mincov} | regle=exclusivite")
        for sequence in unified:
            sequence.seq = sequence.seq.upper()
            nc = na = cov = 0
            for c in Dcols:
                r = sequence.seq[c] if c < len(sequence.seq) else "-"
                fc = FC[c].get(r, 0.0)
                fa = FA[c].get(r, 0.0)
                if max(fc, fa) < vote_floor:
                    continue
                # Exclusivite au plancher : le residu doit etre au-dessus de
                # vote_floor dans UNE classe et en dessous dans l'autre.
                # LISIBILITE vs DISCRIMINATION, deux notions distinctes. La
                # couverture mesure la LISIBILITE : la colonne compte des que le
                # residu porte est connu de l'un des deux profils, meme s'il est
                # commun aux deux. Le vote, lui, exige l'EXCLUSIVITE.
                # Ne compter que les colonnes votantes plafonnait la couverture a
                # 6/8 sur JNK1 -- les colonnes 7 et 12 sont structurellement
                # muettes, leur residu modal etant partage -- ce qui rendait
                # mincov > 0.75 inatteignable et supprimait le seul levier
                # separant les porteurs lisibles des porteurs partiels.
                # Verifie : au reglage retenu (mincov 0.5, delta 4) les deux
                # definitions donnent exactement le meme resultat, 562 CAN /
                # 317 ALT, rho_D 0.75, rho_all 0.81.
                cov += 1
                if fc >= vote_floor and fa < vote_floor:
                    nc += 1
                elif fa >= vote_floor and fc < vote_floor:
                    na += 1
            frac_cov = cov / len(Dcols) if Dcols else 0.0
            sequence.description += (f" vote_nD={len(Dcols)} vote_CAN={nc} vote_ALT={na}"
                                     f" vote_cov={frac_cov:.3f} vote_delta={delta}")
            # RAISON du classement, portee dans la description (en anglais, comme
            # tous les autres champs d'en-tete : bit, e-value, uid, miss_inser).
            # Elle distingue
            # une sequence ILLISIBLE (couverture insuffisante, le vote s'abstient
            # faute d'information) d'une sequence AMBIGUE (lue, mais voix trop
            # partagees). Les deux finissent en undecided et n'ont pas du tout le
            # meme sens.
            if not Dcols:
                sequence.description += " vote_reason=no_discriminant_position"
                undecided.append(sequence)
            elif frac_cov < vote_mincov:
                sequence.description += " vote_reason=low_coverage"
                undecided.append(sequence)
            elif nc - na >= delta:
                sequence.description += " vote_reason=assigned"
                new_can.append(sequence)
            elif na - nc >= delta:
                sequence.description += " vote_reason=assigned"
                new_alt.append(sequence)
            else:
                sequence.description += " vote_reason=low_margin"
                undecided.append(sequence)
        new_can, new_alt, undecided = _resoudre_doublons(
            new_can, new_alt, undecided, len(seed_can), len(seed_alt))
        print(f"[VOTE] CAN {len(new_can)-len(seed_can)} | ALT {len(new_alt)-len(seed_alt)} "
              f"| undecided {len(undecided)}")
        return new_can, new_alt, undecided

    for sequence in unified:
        # Upper the insertions 
        sequence.seq = sequence.seq.upper()


        score_msa1 = calculate_sequence_score(sequence.seq, presence_matrix_can)


        score_msa2 = calculate_sequence_score(sequence.seq, presence_matrix_alt)
     
         # Softmax function (pCAN / pALT = softmax des scores KL-pondérés CAN vs ALT)
        try:
            # Tente le calcul direct
            p_can = math.exp(score_msa1) / (math.exp(score_msa1) + math.exp(score_msa2))
            p_alt = math.exp(score_msa2) / (math.exp(score_msa1) + math.exp(score_msa2))
        except OverflowError:
            # En cas de dépassement, applique la transformation log-sum-exp
            max_score = max(score_msa1, score_msa2)
            exp_score_msa1 = math.exp(score_msa1 - max_score)
            exp_score_msa2 = math.exp(score_msa2 - max_score)
            p_can = exp_score_msa1 / (exp_score_msa1 + exp_score_msa2)
            p_alt = exp_score_msa2 / (exp_score_msa1 + exp_score_msa2)



        new_seq_record = sequence
        new_seq_record.description += f" pCAN: {p_can:.3f}, pALT: {p_alt:.3f}"

        if p_can > treshold_softmax:
            new_can.append(new_seq_record)
        elif p_alt > treshold_softmax:
            new_alt.append(new_seq_record)
        else:
            undecided.append(new_seq_record)



    return new_can, new_alt, undecided


def create_gene_species_dict(exon_table_path):
    # Charger la table d'exons
    exon_df = pd.read_csv(exon_table_path)
    # Créer un dictionnaire sans doublons où GeneID mappe à Species
    gene_species_dict = pd.Series(exon_df.Species.values, index=exon_df.GeneID).to_dict()
    return gene_species_dict

def calculate_kl_divergence(p, q):
    """
    Calcule la divergence KL de p vers q en utilisant rel_entr pour gérer les probabilités de zéro.
    """
    p = np.asarray(p, dtype=np.float64)
    q = np.asarray(q, dtype=np.float64)
    # Ajout d'une petite constante pour éviter le log de zéro
    epsilon = 1e-10
    p += epsilon
    q += epsilon
    return np.sum(rel_entr(p, q))

def calculate_aa_distribution(column):
    """
    Calcule la distribution des acides aminés dans une colonne d'alignement,
    en ignorant les gaps ('-').
    """
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY-'
    counts = {aa: 0 for aa in amino_acids}
    total = 0
    for aa in column:
        if aa in amino_acids:
            counts[aa] += 1
            total += 1
    distribution = [counts[aa] / total if total > 0 else 0 for aa in amino_acids]
    return distribution

def calculate_gap_penalty(column):
    """
    Calcule une pénalité pour une colonne en fonction de la proportion de gaps.
    Un score proche de 1 signifie peu ou pas de gaps, et proche de 0 signifie beaucoup de gaps.
    """ 
    gap_count = column.count('-')
    total = len(column)
    return 1 - (gap_count / total) if total > 0 else 0






def find_important_positions_with_weights(msa1, msa2,output_dir):
    """
    Identifie les positions importantes en fonction de la divergence KL
    et ajuste les poids en les normalisant pour que leur somme fasse 1.
    """
    important_positions = {}


    
    mean_kl_values = []
    for i in range(len(msa1[0].seq)):
        col1 = [record.seq[i] for record in msa1]
        col2 = [record.seq[i] for record in msa2]
        
        dist1 = calculate_aa_distribution(col1)
        dist2 = calculate_aa_distribution(col2)
        
        kl1 = calculate_kl_divergence(dist1, dist2)
        kl2 = calculate_kl_divergence(dist2, dist1)
        
        # Calculer la moyenne des divergences KL pour cette position
        mean_kl = (kl1 + kl2) / 2
        mean_kl_values.append(mean_kl)
        
        # Appliquer une pénalité pour les gaps
        #gap_penalty = calculate_gap_penalty(col1) * calculate_gap_penalty(col2)

        gap_penalty = 1
        
        if mean_kl > 0:
            weighted_kl = mean_kl * gap_penalty
            important_positions[i] = weighted_kl

    mean_value = np.mean(mean_kl_values)
    count_above_5 = sum(1 for kl in mean_kl_values if kl > 5)

    info_file_path = os.path.join(output_dir, "info_kl_position.txt")
    with open(info_file_path, "w") as f:
        f.write(f"Mean of mean_kl: {mean_value:.3f}\n")
        f.write(f"Number of mean_kl > 5: {count_above_5}\n")

  
    #total_weight = len(important_positions)
    #if total_weight > 0:
        #for pos in important_positions:
        #    important_positions[pos] /= total_weight
    
    return important_positions


def generate_hmm_profile(msa_file, hmm_file):
    cmd = f"hhmake -i {msa_file} -o {hmm_file}"
    subprocess.run(cmd, shell=True, check=True)














def generate_hmmer(msa_file, hmm_file, options=""):
    """
    Génère un profil HMM à partir d'un alignement multiple (MSA) en utilisant hmmbuild.
    """
    try:
        #can use --wblosum to clusterise sequence (62% by default)
        cmd = f"hmmbuild --amino {options} {hmm_file} {msa_file}"
        subprocess.run(cmd, shell=True, check=True)
  
    except subprocess.CalledProcessError as e:
        print(f"Erreur lors de la création du profil HMM avec hmmbuild : {e}")





def calculate_sequence_scores_and_ratio(sequences, presence_matrix,a,hmm,output_dir,amino_acids="ACDEFGHIKLMNPQRSTVWY",test=False):
    """
    Calcule les scores pour une liste de séquences par rapport à une matrice de présence.
    """
    scores = []
    ratios = []
    evalues = []
    for seq in sequences:
        score = 0
        for pos, aa in enumerate(seq.seq):
            if aa in amino_acids:
                aa_index = amino_acids.index(aa)
                score += presence_matrix[aa_index, pos]
                ratio = math.exp(score)/math.exp(a)
                if test :
                    print(f"Position {pos}, AA: {aa}, Score: {score}, Ratio: {ratio}")
                e_value = compute_e_value_with_hmmer(seq.seq, hmm, output_dir)

        scores.append(score)
        evalues.append(e_value)
        ratios.append(ratio)
    return scores,ratios,evalues




def align_cons_to_msa(cons_can, msa, gap_char="-"):
    """
    Aligne `cons_can` avec la première séquence d'un MSA sans modifier la première séquence.
    Les gaps de la première séquence du MSA sont respectés.
    Si la séquence alignée devient plus longue que la première séquence du MSA,
    les caractères supplémentaires sont coupés.

    Args:
        cons_can (str): Séquence à aligner.
        msa (MultipleSeqAlignment): Alignement multiple des séquences.
        gap_char (str): Caractère utilisé pour représenter les gaps (par défaut "-").

    Returns:
        aligned_cons (str): La séquence `cons_can` alignée pour correspondre à la structure de la première séquence du MSA.
    """
    # Récupérer la première séquence du MSA
    first_seq = str(msa[0].seq)

    aligned_cons = []  # Pour construire la séquence alignée
    cons_index = 0     # Index actuel dans `cons_can`

    # Parcourir la première séquence du MSA pour insérer les gaps dans cons_can
    for char in first_seq:
        if char == gap_char:
            # Ajouter un gap correspondant
            aligned_cons.append(gap_char)
        else:
            if cons_index < len(cons_can):
                # Ajouter le prochain caractère de cons_can
                aligned_cons.append(cons_can[cons_index])
                cons_index += 1
            else:
                # Si cons_can est épuisé, ajouter un gap
                aligned_cons.append(gap_char)

    # Transformer la liste en chaîne de caractères
    aligned_cons = "".join(aligned_cons)

    # Couper `aligned_cons` pour qu'elle ait la même longueur que la première séquence du MSA
    if len(aligned_cons) > len(first_seq):
        aligned_cons = aligned_cons[:len(first_seq)]

    return aligned_cons

def plot_histogram(scores_seed, scores_a3m, scores_simulated, scores_simulated_hmm, output_folder, title, score_ref):
    """
    Trace un histogramme des scores pour Seed, A3M, Simulated, et Simulated from HMM, affichant les counts (non normalisés).
    Ajoute une barre verticale pour un seul score de référence.
    
    Arguments :
    - scores_seed : Liste des scores Seed.
    - scores_a3m : Liste des scores A3M.
    - scores_simulated : Liste des scores Simulated.
    - scores_simulated_hmm : Liste des scores Simulated from HMM.
    - output_folder : Dossier où sauvegarder le graphique.
    - title : Titre du graphique.
    - score_ref : Score de référence (valeur unique).
    """
    output_file = output_folder + "/scores_" + title + ".png"
    
    # Créer le plot
    plt.figure(figsize=(12, 8))
    
    # Histogramme des scores Seed, A3M, Simulated, et Simulated from HMM
    plt.hist(scores_seed, bins=50, alpha=0.7, label="Seed Scores", density=False)
    plt.hist(scores_a3m, bins=50, alpha=0.7, label="A3M Scores", density=False)
    plt.hist(scores_simulated, bins=50, alpha=0.7, label="Simulated Scores", density=False)
    plt.hist(scores_simulated_hmm, bins=50, alpha=0.7, label="Simulated from HMM Scores", density=False)
    
    # Ajouter la barre verticale pour le score de référence
    plt.axvline(score_ref, color='black', linestyle='--', label=f"Reference Score: {score_ref}")
    
    # Ajouter le titre et les labels
    plt.title("Distribution des scores Seed, A3M, Simulated et Simulated from HMM - " + title)
    plt.xlabel("Score")
    plt.ylabel("Count")
    plt.legend()
    
    # Sauvegarder le graphique
    plt.savefig(output_file, dpi=300)
    plt.close()  # Fermer la figure pour éviter les conflits dans les exécutions répétées


def compute_e_value_with_hmmer(
    sequence,
    hmm_path,
    output_dir,
    debug=False
):
    """
    Compute both the full-sequence E-value and bit-score for a single sequence
    against a given HMM using hmmsearch.

    Parameters:
        sequence (str): The sequence to be scored (amino acid).
        hmm_path (str): Path to the HMM file.
        output_dir (str): Directory to store temporary output files.
        debug (bool): If True, keeps temporary files for debugging.

    Returns:
        tuple: (e_value: str, bit_score: float)
    """

    temp_dir   = os.path.join(output_dir, "temp_hmmsearch")
    os.makedirs(temp_dir, exist_ok=True)
    fasta_path = os.path.join(temp_dir, "tmp_seq.fasta")
    tblout_path= os.path.join(temp_dir, "tmp_tblout.txt")

    # clean up incoming sequence
    seq = str(sequence).replace("-", "").strip()
    if not seq:
        raise ValueError("Input sequence is empty or invalid.")

    # write FASTA
    with open(fasta_path, "w") as f:
        f.write(">sequence\n" + seq + "\n")

    # run hmmsearch
    cmd = ["hmmsearch", "--tblout", tblout_path, hmm_path, fasta_path]
    try:
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except subprocess.CalledProcessError as e:
        print(f"HMMER failed (code {e.returncode})")
        print("STDOUT:", e.stdout.decode())
        print("STDERR:", e.stderr.decode())
        raise

    # parse first non-comment line
    e_value = "inf"
    bit_score = 0.0
    try:
        with open(tblout_path) as tbl:
            for line in tbl:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.split()
                # E-value at index 4, bit-score at index 5
                e_value   = parts[4]
                try:
                    bit_score = float(parts[5])
                except ValueError:
                    bit_score = 0.0
                break
    except FileNotFoundError:
        raise RuntimeError(f"tblout missing: {tblout_path}")

    # cleanup
    if not debug:
        for p in (fasta_path, tblout_path):
            if os.path.exists(p):
                os.remove(p)
    else:
        print(f"Debug: retained {temp_dir}")

    return e_value, bit_score


def compute_e_values_with_hmmer_batch(
    sequences,
    hmm_path,
    output_dir,
    debug=False
):
    """
    Compute E-values and bit-scores for multiple sequences against a given HMM
    using a single hmmsearch call.

    Parameters:
        sequences (list[tuple[str, str]]): [(name, sequence), ...] with sequences cleaned of gaps.
        hmm_path (str): Path to the HMM file.
        output_dir (str): Directory to store temporary output files.
        debug (bool): If True, keeps temporary files for debugging.

    Returns:
        dict: {name: (e_value: str, bit_score: float)}
    """
    temp_dir = os.path.join(output_dir, "temp_hmmsearch")
    os.makedirs(temp_dir, exist_ok=True)
    fasta_path = os.path.join(temp_dir, "tmp_batch.fasta")
    tblout_path = os.path.join(temp_dir, "tmp_batch_tblout.txt")

    with open(fasta_path, "w") as f:
        for name, seq in sequences:
            if not seq:
                raise ValueError("Input sequence is empty or invalid.")
            f.write(f">{name}\n{seq}\n")

    cmd = ["hmmsearch", "--tblout", tblout_path, hmm_path, fasta_path]
    try:
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except subprocess.CalledProcessError as e:
        print(f"HMMER failed (code {e.returncode})")
        print("STDOUT:", e.stdout.decode())
        print("STDERR:", e.stderr.decode())
        raise

    results = {}
    try:
        with open(tblout_path) as tbl:
            for line in tbl:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.split()
                target = parts[0]
                e_value = parts[4]
                try:
                    bit_score = float(parts[5])
                except ValueError:
                    bit_score = 0.0
                if target not in results:
                    results[target] = (e_value, bit_score)
    except FileNotFoundError:
        raise RuntimeError(f"tblout missing: {tblout_path}")

    for name, _ in sequences:
        if name not in results:
            results[name] = ("inf", 0.0)

    if not debug:
        for p in (fasta_path, tblout_path):
            if os.path.exists(p):
                os.remove(p)
    else:
        print(f"Debug: retained {temp_dir}")

    return results


def compute_relent_p_relE(hmm_path):
    """
    Calcule "relent" et "p relE" en utilisant `hmmstat`.

    Parameters:
        hmm_path (str): chemin vers le fichier .hmm

    Returns:
        tuple: (relent, p_relE) en bits/position, ou (None, None) si erreur
    """
    try:
        # Appel à hmmstat
        proc = subprocess.run(
            ['hmmstat', hmm_path],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True
        )
        # Erreur si hmmstat renvoie un code non nul
        if proc.returncode != 0:
            return None, None

        # Extraire les lignes utiles (sans #)
        data_lines = [l for l in proc.stdout.splitlines() if l and not l.startswith('#')]
        if not data_lines:
            return None, None

        # Première ligne de données = premier profil
        cols = data_lines[0].split()
        # champs : idx=0, name=1, accession=2, nseq=3, eff_nseq=4, M=5, relent=6, info=7, p_relE=8, compKL=9
        try:
            relent = float(cols[6])
            p_relE = float(cols[8])
        except (IndexError, ValueError):
            return None, None

        return relent, p_relE

    except Exception:
        return None, None

def consensus_from_msa(msa, fmt="fasta"):
    """
    Calcule une séquence consensus souple à partir d'un MSA.

    Args:
        msa (str or list): Chemin vers le MSA ou liste de SeqRecord.
        fmt (str): Format du fichier (par défaut "fasta").

    Returns:
        str: Séquence consensus.
    """
    # Chargement flexible
    if isinstance(msa, str):
        alignment = AlignIO.read(msa, fmt)
    elif isinstance(msa, list):
        alignment = MultipleSeqAlignment(msa)
    else:
        raise TypeError("msa must be a filepath or a list of SeqRecord.")

    if len(alignment) == 0 or alignment.get_alignment_length() == 0:
        return ""

    consensus = []
    for i in range(alignment.get_alignment_length()):
        column = alignment[:, i]
        counts = Counter(column)

        max_count = max(counts.values(), default=0)
        candidates = [res for res, c in counts.items() if c == max_count]

        # Séparer acides aminés vs gaps/ambigus
        aa_cands = [res for res in candidates if res.isalpha() and res.isupper() and res not in ('X', '-')]

        if aa_cands:
            # Choix avec meilleur score BLOSUM62 si ex-aequo
            def self_score(a): return blosum62.get((a, a), 0)
            best = max(aa_cands, key=self_score)
        else:
            # fallback : préférer '-' > 'X' > autres
            if '-' in candidates:
                best = '-'
            elif 'X' in candidates:
                best = 'X'
            else:
                best = candidates[0]  # tout sauf None

        consensus.append(best)

    return "".join(consensus)

def _seq_uid(seq) -> str:
    """Hash court (8 hex) de la séquence dégappée majuscule.
    Rend chaque séquence traçable dans les sorties même lorsque l'id est répété
    (id INCHANGÉ -> résolution d'espèce/BOTH intacte). Même séquence -> même uid,
    séquence différente -> uid différent."""
    s = str(seq).replace('-', '').upper()
    return hashlib.sha1(s.encode()).hexdigest()[:8]


_SEED_PREFIXES = ("ENS", "Wb", "WB")


def est_seed(rec):
    """Un seed vient de l'annotation (Ensembl, WormBase), pas de la recherche
    d'homologues. Les deux casses "Wb" et "WB" sont acceptees : le pipeline
    testait l'une ici et l'autre dans Prepare_redistribution."""
    return str(rec.id).split()[0].startswith(_SEED_PREFIXES)


def _dedup_avant_vote(records):
    """Une PROTEINE = une sequence = un vote. Appliquee AVANT le vote.

    Pourquoi avant et non apres. Le pool contient plusieurs enregistrements pour
    un meme identifiant : des copies strictes, mais aussi des fenetres dont les
    bornes different d'un residu selon l'alignement, et le meme identifiant peut
    figurer dans les DEUX chemins exclusifs. Chacun vote alors separement, et
    deux enregistrements d'une meme proteine peuvent recevoir des etiquettes
    opposees -- une contradiction qui n'a aucun sens biologique. _dedup_id_uid(),
    qui agit apres le vote et dont la cle est (id, hash), ne les voit pas :
    des bornes differentes donnent des hash differents.

    Regle. Un seul enregistrement par identifiant : la fenetre la plus LONGUE
    (la plus lisible aux positions discriminantes), et a egalite la meilleure
    e-value. Ne recoit que des recrues : les seeds sont ecartes en amont.
    """
    import re as _re
    def _ev(rec):
        m = _re.search(r"e-value=([\deE.+-]+)", rec.description)
        try:
            return float(m.group(1)) if m else float("inf")
        except ValueError:
            return float("inf")
    best = {}
    for rec in records:
        rid = str(rec.id).split()[0]
        cle = (len(str(rec.seq).replace("-", "")), -_ev(rec))
        if rid not in best or cle > best[rid][0]:
            best[rid] = (cle, rec)
    gardes = [v[1] for v in best.values()]
    n = len(records) - len(gardes)
    if n:
        print(f"[dedup avant vote] {len(records)} -> {len(gardes)} sequences "
              f"({n} enregistrements retires, une proteine = un vote)")
    return gardes


def _resoudre_doublons(new_can, new_alt, undecided, n_seed_can, n_seed_alt):
    """Une PROTEINE = UN VOTE. Resout, apres le vote, les enregistrements
    multiples d'un meme identifiant (hors seeds).

    - Si toutes les versions d'un identifiant recoivent la MEME etiquette, on
      garde la plus longue (la fenetre la plus lisible aux positions
      discriminantes) et on supprime les autres : c'est la meme proteine.
    - Si elles se CONTREDISENT, aucune n'est fiable : toutes partent en
      undecided avec vote_reason=duplicates_disagree. Trancher reviendrait a
      choisir au hasard entre deux etiquettes opposees pour une seule proteine.

    Les seeds ne sont pas concernes : leurs deux isoformes partagent legitimement
    un identifiant et portent des sequences differentes.
    """
    seeds_can, rec_can = new_can[:n_seed_can], new_can[n_seed_can:]
    seeds_alt, rec_alt = new_alt[:n_seed_alt], new_alt[n_seed_alt:]
    par = {}
    for lab, recs in (("CAN", rec_can), ("ALT", rec_alt)):
        for r in recs:
            par.setdefault(str(r.id).split()[0], []).append((lab, r))
    garde_can, garde_alt, conflits = [], [], []
    n_sup = 0
    for rid, items in par.items():
        if len({lab for lab, _ in items}) > 1:
            for _, r in items:
                r.description += " vote_reason=duplicates_disagree"
                conflits.append(r)
            continue
        lab = items[0][0]
        meilleur = max(items, key=lambda it: len(str(it[1].seq).replace("-", "")))[1]
        n_sup += len(items) - 1
        (garde_can if lab == "CAN" else garde_alt).append(meilleur)
    if n_sup or conflits:
        print(f"[doublons] {n_sup} enregistrements redondants supprimes (versions "
              f"d'accord), {len(conflits)} envoyes en undecided (versions en desaccord)")
    return seeds_can + garde_can, seeds_alt + garde_alt, undecided + conflits


def _dedup_id_uid(records):
    """Retire les doublons stricts d'un MSA : meme identifiant ET meme sequence.

    La cle est (rec.id, _seq_uid(rec.seq)). Elle PRESERVE deux isoformes d'un
    meme gene -- elles partagent l'identifiant mais pas la sequence, donc pas
    l'uid. Une deduplication par identifiant seul en perdrait une.

    Les doublons stricts viennent de l'amont (pool et etape d'alignement), pas
    du vote : mesure du 21/10/2026 sur les six evenements, 1723 doublons sur
    6349 sequences (27 %), de 0 sur IKBIP_ev1 a 1021 sur ENSG00000196876.
    Les retirer ne change ni les MRCA (aucun identifiant ne disparait) ni le
    Neff90 (des copies identiques tombent dans le meme groupe a 90 %) ; seuls
    les effectifs changent.
    """
    vus, gardes = set(), []
    for rec in records:
        cle = (rec.id, _seq_uid(rec.seq))
        if cle in vus:
            continue
        vus.add(cle)
        gardes.append(rec)
    return gardes


def filtered_msa(ali, evalue_threshold, hmm, output_dir, seed_ali, output_txt, path,
                 bit_threshold=None, bit_res_threshold=None, dedup=True):
    """
    Annote toutes les séquences avec bit-score, bit/res et e-value HMM.
    Filtre selon les seuils fournis (tous optionnels, combinés en AND).

    Args:
        ali (list of SeqRecord): Alignement.
        evalue_threshold (float): Seuil e-value (None = désactivé).
        hmm (str): Fichier HMM.
        bit_threshold (float): Seuil bit-score min (None = désactivé).
        bit_res_threshold (float): Seuil bit/res min (None = désactivé).
        dedup (bool): retire du MSA filtré les doublons stricts -- même
            identifiant ET même séquence (clé (id, uid)). Les deux isoformes
            d'un même gène sont préservées, leurs séquences différant.
            Défaut True ; passer False pour retrouver le comportement
            antérieur au 21/10/2026.

    Returns:
        tuple: (filtered, no_filtered)
            - filtered: Liste de SeqRecord ayant passé le filtre
            - no_filtered: MSA complet avec descriptions annotées
    """
    if evalue_threshold is None:
        evalue_threshold = float('inf')
    filtered = []
    annotated = []
    print(f"[DEBUG filtered_msa] path={path} nseq={len(ali)} nseed={len(seed_ali)} hmm={hmm}")

    # Consensus & longueur utile
    consensus = consensus_from_msa(ali)
    consensus_seed = consensus_from_msa(seed_ali)
    clean_len = len(consensus_seed.replace('-', ''))
    relent, p_relE = compute_relent_p_relE(hmm)


    if clean_len < 5:
        print(f"[!] Consensus too short ({clean_len} residues). No filtering applied.")
        for rec in ali:
            if rec.seq.count('-') == len(rec.seq):  
                evalue = float('inf')
            else :
                evalue = compute_e_value_for_Ensembl(rec.seq, ali)
            rec.description += f" (e-value={evalue:.2e}) uid={_seq_uid(rec.seq)}"
            annotated.append(rec)
            if evalue <= evalue_threshold:
                filtered.append(rec)
        if dedup:
            filtered = _dedup_id_uid(filtered)
        return filtered, annotated

    # Score consensus
    evalue_cons, bit_cons = compute_e_value_with_hmmer(consensus_seed, hmm, output_dir)
    evalue_cons = float(evalue_cons)

    print(f"Consensus Seed: {consensus_seed}")
    print(f"Consensus Full: {consensus}")
    print(f"Length (no gaps): {clean_len}")
    print(f"E-value (consensus): {evalue_cons:.2e}")
    print(f"Relent: {relent}, p_relE: {p_relE}")

    #write info file
    with open(output_txt, "a") as f:
        f.write(f"Path: {path}\n")
        f.write(f"Consensus Seed: {consensus_seed}\n")
        f.write(f"Consensus Full: {consensus}\n")
        f.write(f"Length (no gaps): {clean_len}\n")
        f.write(f"E-value (consensus): {evalue_cons:.2e}\n")
        f.write(f"Relent: {relent}, p_relE: {p_relE}\n")
    


    # Traitement
    batch_inputs = []
    batch_name_by_index = {}
    for idx, rec in enumerate(ali):
        if rec.seq.count('-') == len(rec.seq):
            continue
        clean_seq = str(rec.seq).replace('-', '').strip()
        if not clean_seq:
            raise ValueError("Input sequence is empty or invalid.")
        name = f"{rec.id}__{idx}"
        batch_inputs.append((name, clean_seq))
        batch_name_by_index[idx] = name

    if batch_inputs:
        batch_results = compute_e_values_with_hmmer_batch(batch_inputs, hmm, output_dir)
    else:
        batch_results = {}

    for idx, rec in enumerate(ali):
        if rec.seq.count('-') == len(rec.seq):
            evalue = float('inf')
            bit = 0.0
        else:
            name = batch_name_by_index.get(idx)
            if name and name in batch_results:
                evalue, bit = batch_results[name]
            else:
                evalue, bit = ("inf", 0.0)

        #search for miss inser in description
        miss_inser = re.search(r"miss_inser=(\d+)", rec.description)
        if miss_inser:
            miss_inser = int(miss_inser.group(1))
        else : 
            miss_inser = 0

        

        evalue = float(evalue)
        bit = float(bit) if bit != "inf" else None

        if bit is not None:
            seq_no_gap = str(rec.seq).replace('-', '')
            seq_len = len(seq_no_gap) if seq_no_gap else 1
            bit_per_res = bit / seq_len
            rec.description += f" bit={bit:.2f}, bit/res={bit_per_res:.3f}, e-value={evalue:.2e}"
            passes = miss_inser == 0
            if evalue_threshold is not None and evalue > evalue_threshold:
                passes = False
            if bit_threshold is not None and bit < bit_threshold:
                passes = False
            if bit_res_threshold is not None and bit_per_res < bit_res_threshold:
                passes = False
            if passes:
                filtered.append(rec)
        else:
            evalue = compute_e_value_for_Ensembl(rec.seq, ali)
            rec.description += f" bit=NA, e-value={evalue:.2e}"
            passes = miss_inser == 0
            if evalue_threshold is not None and evalue > evalue_threshold:
                passes = False
            if passes:
                filtered.append(rec)

        rec.description += f" uid={_seq_uid(rec.seq)}"
        annotated.append(rec)

    if dedup:
        n_av = len(filtered)
        filtered = _dedup_id_uid(filtered)
        if n_av != len(filtered):
            print(f"[dedup] {path}: {n_av} -> {len(filtered)} sequences "
                  f"({n_av - len(filtered)} doublons id+uid retires)")

    return filtered, annotated




if __name__ == "__main__":
        parser = argparse.ArgumentParser(description="redistribution.")
        parser.add_argument("gene_name", type=str, help="Répertoire du gène.")
        parser.add_argument("base_dir", type=str, help="Répertoire de base contenant les scripts.")
        parser.add_argument("output_dir", type=str, help="Répertoire de sortie pour les gènes.")
        parser.add_argument("shire_dir", type=str, help="Répertoire de sortie pour les résultats.")
        parser.add_argument("--filter_evalue",   type=float, default=1e-2, help="E-value threshold for HMM filtering.")
        parser.add_argument("--filter_bit",      type=float, default=None, help="Min bit-score to keep (optional).")
        parser.add_argument("--filter_bit_res",  type=float, default=None, help="Min bit/residue to keep (optional).")
        parser.add_argument("--treshold_softmax", type=float, default=VOTE_DEFAULTS["treshold_softmax"], help="Seuil de softmax pour la redistribution.")
        parser.add_argument("--assign", choices=["vote", "softmax"], default=VOTE_DEFAULTS["assign"],
                            help="Methode d'assignation CAN/ALT du pool (defaut: vote).")
        parser.add_argument("--vote_kl_thr", type=float, default=VOTE_DEFAULTS["kl_thr"],
                            help="Vote : poids KL minimal d'une colonne discriminante.")
        parser.add_argument("--vote_floor", type=float, default=VOTE_DEFAULTS["floor"],
                            help="Vote : frequence minimale du residu pour qu'une colonne soit lue.")
        parser.add_argument("--vote_mincov", type=float, default=VOTE_DEFAULTS["mincov"],
                            help="Vote : fraction minimale de D que la sequence doit lire (defaut: stringent).")
        parser.add_argument("--vote_min_agree", type=int, default=VOTE_DEFAULTS["min_agree"],
                            help="Vote : plancher absolu de l'ecart de voix.")
        parser.add_argument("--vote_agree_frac", type=float, default=VOTE_DEFAULTS["agree_frac"],
                            help="Vote : part adaptative de l'ecart exige (round(frac*|D|)) (defaut: stringent).")
        parser.add_argument("--ali_can", type=str, default="can_ali.fasta", help="Nom du fichier de sortie pour l'alignement CAN.")
        parser.add_argument("--ali_alt", type=str, default="alt_ali.fasta", help="Nom du fichier de sortie pour l'alignement ALT.")



        args = parser.parse_args()

        gene_dir = os.path.join(args.output_dir, args.gene_name, args.shire_dir)


        base_path = os.path.join(gene_dir, "New_alignement/exclusif_paths/")

        METHOD = 0 # 1 for redistribution with uni, 0 for redistribution with already align

        
        #input aligned 
        seed_can_fasta_path = os.path.join(base_path, "seed_CAN.fasta")
        seed_alt_fasta_path = os.path.join(base_path, "seed_ALT.fasta")
        can_aligned_fasta_path = os.path.join(base_path, "CAN_ori_aligned.fasta")
        alt_aligned_fasta_path = os.path.join(base_path, "ALT_ori_aligned.fasta")

        unified_fasta_to_align = os.path.join(base_path, "unified.fasta")

        seed_unified_aligned = os.path.join(base_path, "seed_unified_aligned.fasta")
        seed_unified_aligned_hmm = os.path.join(base_path, "seed_unified_aligned.hmm")

        filter_evalue   = args.filter_evalue
        filter_bit      = args.filter_bit
        filter_bit_res  = args.filter_bit_res

        #output 

        ali_can = os.path.join(base_path, args.ali_can)
        ali_alt = os.path.join(base_path, args.ali_alt)
        #no filtered
        ali_can_no_filtered = os.path.join(base_path, "can_ali_no_filtered.fasta")
        ali_alt_no_filtered = os.path.join(base_path, "alt_ali_no_filtered.fasta")
        undecided_fasta = os.path.join(base_path, "undecided.fasta")

        #info bin_class 
        #if it exist make it blank

        info_filtr = os.path.join(base_path, "infos_f.txt")
        if os.path.exists(info_filtr):
            with open(info_filtr, "w") as f:
                f.write("")
       


        #Test if seed can and alt are well aligned (sequence length)
        seed_can = list(AlignIO.read(seed_can_fasta_path, "fasta"))
        seed_alt = list(AlignIO.read(seed_alt_fasta_path, "fasta"))

        #Build hmm seeds
        can_hmm = os.path.join(base_path, "can_seed_hmmer.hmm")
        alt_hmm = os.path.join(base_path, "alt_seed_hmmer.hmm")
        if not os.path.exists(can_hmm):
            generate_hmmer(seed_can_fasta_path, can_hmm)
        if not os.path.exists(alt_hmm):
            generate_hmmer(seed_alt_fasta_path, alt_hmm)




        if len(seed_can[0].seq) != len(seed_alt[0].seq):
            print("The seed CAN and ALT sequences are not aligned correctly, no redistribution will be done.")

            seed_can_ori = list(AlignIO.read(seed_can_fasta_path, "fasta"))
            seed_alt_ori = list(AlignIO.read(seed_alt_fasta_path, "fasta"))
            can_ori = list(AlignIO.read(can_aligned_fasta_path, "fasta"))
            alt_ori = list(AlignIO.read(alt_aligned_fasta_path, "fasta"))
            # Combine the sequences from seed and ori
            can = seed_can_ori + can_ori
            alt = seed_alt_ori + alt_ori

            # Create HMM
            


            filterded_can = filtered_msa(can, filter_evalue, can_hmm, base_path, seed_can, info_filtr, "can", bit_threshold=filter_bit, bit_res_threshold=filter_bit_res)
            filterded_alt = filtered_msa(alt, filter_evalue, alt_hmm, base_path, seed_alt, info_filtr, "alt", bit_threshold=filter_bit, bit_res_threshold=filter_bit_res)





        else :
            print("Redistribution of sequences between CAN and ALT alignments.")

            
            if METHOD == 1 :
                print("Method with HMM")
                
                

            else : 
                




                new_can, new_alt, undecided = redistribution(can_aligned_fasta_path,alt_aligned_fasta_path,seed_can_fasta_path, 
                                                             seed_alt_fasta_path,base_path,treshold_softmax= args.treshold_softmax,
                                                             assign=args.assign,
                                                             vote_kl_thr=args.vote_kl_thr,
                                                             vote_floor=args.vote_floor,
                                                             vote_mincov=args.vote_mincov,
                                                             vote_min_agree=args.vote_min_agree,
                                                             vote_agree_frac=args.vote_agree_frac)
                
                # no filterd printed 
                
                AlignIO.write(MultipleSeqAlignment(undecided), undecided_fasta, "fasta")

                # Print number of sequences undecided
                print(f"Number of undecided sequences: {len(undecided)}")
                # Filtered sequences

                print("filter can")
                filterded_can,no_filter_can = filtered_msa(new_can, filter_evalue, can_hmm, base_path, seed_can, info_filtr, "can", bit_threshold=filter_bit, bit_res_threshold=filter_bit_res)
                print("filter alt")
                filterded_alt,no_filter_alt = filtered_msa(new_alt, filter_evalue, alt_hmm, base_path, seed_alt, info_filtr, "alt", bit_threshold=filter_bit, bit_res_threshold=filter_bit_res)

                AlignIO.write(MultipleSeqAlignment(no_filter_can), ali_can_no_filtered, "fasta")
                AlignIO.write(MultipleSeqAlignment(no_filter_alt), ali_alt_no_filtered, "fasta")
                AlignIO.write(MultipleSeqAlignment(filterded_can), ali_can, "fasta")
                AlignIO.write(MultipleSeqAlignment(filterded_alt), ali_alt, "fasta")
                print(f"Number of sequences in CAN after redistribution: {len(filterded_can)}")
                print(f"Number of sequences in ALT after redistribution: {len(filterded_alt)}")





     
            
            

