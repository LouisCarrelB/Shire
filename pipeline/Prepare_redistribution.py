#!/usr/bin/env python3

import os
import sys
import subprocess
import shutil 
from Bio import SeqIO
import argparse
from Bio.Align import MultipleSeqAlignment
from Bio import pairwise2
from Bio.pairwise2 import format_alignment
from Bio.Align import MultipleSeqAlignment
from Bio import AlignIO, Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from Alignement_ESG import generate_hmmer, place_insertions_in_holes
from query_vs_query import query_vs_query
import tempfile






def clean_msa(input_file, gap_threshold=1.0, reference_id=None, format="fasta", suffixe=None):
    """
    Charge un MSA et supprime les colonnes trop gapées.
    Si un reference_id est fourni, tronque aussi les bords
    où cette séquence a des gaps.
    Un suffixe peut être ajouté aux identifiants des séquences.

    Args:
        input_file (str): Chemin vers le fichier MSA.
        gap_threshold (float): Seuil de gaps max autorisé par colonne (entre 0 et 1).
        reference_id (str, optional): ID utilisé pour tronquer les colonnes aux bords avec gaps.
        format (str): Format du fichier MSA (par défaut: "fasta").
        suffixe (str, optional): Suffixe à ajouter aux IDs des séquences (ex: "_alt").

    Returns:
        MultipleSeqAlignment: L'alignement nettoyé.
    """
    alignment = AlignIO.read(input_file, format)
    num_seqs = len(alignment)
    aln_len = alignment.get_alignment_length()

    # Phase 1 : suppression des colonnes trop gapées
    kept_columns = []
    for i in range(aln_len):
        gap_count = sum(1 for rec in alignment if rec.seq[i] == '-')
        if (gap_count / num_seqs) < gap_threshold:
            kept_columns.append(i)

    # Phase 2 : tronquage des bords selon une séquence de référence

    if reference_id:
        ref_seq = next((rec for rec in alignment if rec.id == reference_id), None)
        if ref_seq is None:
            raise ValueError(f"L'identifiant '{reference_id}' n'existe pas dans l'alignement.")
        ref_str = str(ref_seq.seq)
        first_non_gap = next((i for i in kept_columns if ref_str[i] != '-'), None)
        last_non_gap = next((i for i in reversed(kept_columns) if ref_str[i] != '-'), None)
        if first_non_gap is not None and last_non_gap is not None:
            kept_columns = [i for i in kept_columns if first_non_gap <= i <= last_non_gap]

    # Reconstruction de l'alignement nettoyé avec suffixe
    new_alignment = MultipleSeqAlignment([
        SeqRecord(
            Seq(''.join(rec.seq[i] for i in kept_columns)),
            id=rec.id + suffixe if suffixe else rec.id,
            description=""
        )
        for rec in alignment
    ])

    return new_alignment


def align_sequences_with_mafft(input_fasta, output_fasta):
    """
    Aligne les séquences en utilisant MAFFT.
    """
   

    cmd = f"mafft --6merpair {input_fasta} > {output_fasta}"
    subprocess.run(cmd, shell=True, check=True)
    print(f"Alignement sauvegardé dans {output_fasta}")




def align_mafft_seed(seed_raw_can,seed_raw_alt,seed_can_fasta_path,seed_alt_fasta_path,base_path,can_gene,alt_gene,seed_aligned,seed_aligned_hmm) :
    def _fallback_copy_raw_seed(reason):
        print(f"[WARN] {reason}")
        print("[WARN] Fallback: copy raw seed files without re-alignment.")
        shutil.copy(seed_raw_can, seed_can_fasta_path)
        shutil.copy(seed_raw_alt, seed_alt_fasta_path)

    try:
        print("Alignement with MAFFT")

        # clean the two MSAs
        clean_can = clean_msa(seed_raw_can, reference_id=can_gene, format="fasta", suffixe="_can")
        clean_alt = clean_msa(seed_raw_alt, reference_id=alt_gene, format="fasta", suffixe="_alt")

        # make a common MSA for both can and alt
        common_msa_unaligned = os.path.join(base_path, "common_seed_msa_unaligned.fasta")
        with open(common_msa_unaligned, "w") as out_handle:
            SeqIO.write(list(clean_can) + list(clean_alt), out_handle, "fasta")

        # Align the cleaned sequences with MAFFT
        align_sequences_with_mafft(common_msa_unaligned, seed_aligned)

        # Separate the seed_aligned into two files
        can_aligned = []
        alt_aligned = []
        for record in SeqIO.parse(seed_aligned, "fasta"):
            if record.id.endswith("_can"):
                can_aligned.append(record)
            elif record.id.endswith("_alt"):
                alt_aligned.append(record)

        if not can_aligned or not alt_aligned:
            raise ValueError("MAFFT output does not contain both '_can' and '_alt' records.")

        for rec in can_aligned:
            rec.id = rec.id.removesuffix("_can")
            rec.name = rec.name.removesuffix("_can")
            rec.description = rec.description.replace("_can", "")

        for rec in alt_aligned:
            rec.id = rec.id.removesuffix("_alt")
            rec.name = rec.name.removesuffix("_alt")
            rec.description = rec.description.replace("_alt", "")

        # Write the aligned sequences to the output files
        with open(seed_can_fasta_path, "w") as can_handle:
            SeqIO.write(can_aligned, can_handle, "fasta")
        with open(seed_alt_fasta_path, "w") as alt_handle:
            SeqIO.write(alt_aligned, alt_handle, "fasta")

        try:
            generate_hmmer(seed_aligned, seed_aligned_hmm)
        except Exception as exc:
            print(f"[WARN] Failed to build unified seed HMM: {exc}")

        return
    except Exception as exc:
        _fallback_copy_raw_seed(f"MAFFT seed alignment failed: {exc}")
        return
        
def _mafft_auto(records):
    """Ré-aligne un jeu de séquences (dégappées) avec MAFFT --auto."""
    rr = [SeqRecord(Seq(str(r.seq).replace('-', '').upper()), id=r.id, description="")
          for r in records]
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as f:
        SeqIO.write(rr, f, "fasta"); inp = f.name
    outp = inp + ".aln"
    subprocess.run(f"mafft --auto --anysymbol {inp} > {outp}",
                   shell=True, check=True, stderr=subprocess.DEVNULL)
    al = list(SeqIO.parse(outp, "fasta")); os.remove(inp); os.remove(outp)
    return al


def align_qvq_seed(seed_raw_can, seed_raw_alt, seed_can_fasta_path, seed_alt_fasta_path,
                   base_path, can_gene, alt_gene, seed_aligned, seed_aligned_hmm):
    """Harmonisation query-vs-query (qvq) — remplace l'alignement conjoint MAFFT --6merpair.

    Chaque chemin (CAN / ALT) est aligné INDÉPENDAMMENT (MAFFT --auto), puis les deux cadres
    sont recollés uniquement via leurs séquences query humaines (Needleman-Wunsch global,
    BLOSUM62, end-gaps pénalisés). L'alignement interne de chaque chemin n'est jamais forcé
    contre l'autre -> les flancs constitutifs partagés restent en registre (cf. benchmark
    alignement, Supp. Fig. : registre des ancres 100% vs 96% pour --6merpair)."""
    def _fallback_copy_raw_seed(reason):
        print(f"[WARN] {reason}")
        print("[WARN] Fallback: copy raw seed files without re-alignment.")
        shutil.copy(seed_raw_can, seed_can_fasta_path)
        shutil.copy(seed_raw_alt, seed_alt_fasta_path)

    try:
        print("Alignement seed with query-vs-query (qvq)")

        # tronque chaque seed à l'empan de sa query (comme le chemin --6merpair)
        clean_can = clean_msa(seed_raw_can, reference_id=can_gene, format="fasta")
        clean_alt = clean_msa(seed_raw_alt, reference_id=alt_gene, format="fasta")

        # ré-aligne chaque chemin indépendamment
        cm = _mafft_auto(clean_can)
        am = _mafft_auto(clean_alt)

        # recolle les deux cadres via les queries humaines (NW global)
        can_pairs, alt_pairs = query_vs_query(cm, am, can_gene, alt_gene)
        can_aligned = [SeqRecord(Seq(s), id=i, description="") for i, s in can_pairs]
        alt_aligned = [SeqRecord(Seq(s), id=i, description="") for i, s in alt_pairs]

        if not can_aligned or not alt_aligned:
            raise ValueError("qvq output vide pour CAN ou ALT.")

        with open(seed_can_fasta_path, "w") as h:
            SeqIO.write(can_aligned, h, "fasta")
        with open(seed_alt_fasta_path, "w") as h:
            SeqIO.write(alt_aligned, h, "fasta")

        # cadre commun -> concatène les deux MSA pour le HMM unifié
        unified = ([SeqRecord(r.seq, id=r.id + "_can", description="") for r in can_aligned]
                   + [SeqRecord(r.seq, id=r.id + "_alt", description="") for r in alt_aligned])
        with open(seed_aligned, "w") as h:
            SeqIO.write(unified, h, "fasta")

        try:
            generate_hmmer(seed_aligned, seed_aligned_hmm)
        except Exception as exc:
            print(f"[WARN] Failed to build unified seed HMM: {exc}")

        return
    except Exception as exc:
        _fallback_copy_raw_seed(f"qvq seed alignment failed: {exc}")
        return


def align_to_query(ori_input, query_record):
    """
    Réaligne les séquences ori à la séquence query alignée,
    en insérant les gaps aux bons endroits selon des règles précises.

    - Les insertions en minuscules ne comblent que les trous internes du modèle.
    - On loge au plus `gap_len` insertions par zone de gap (largeur du trou).
    - Les surplus sont supprimés et comptés dans "miss_inser".

    Le placement est délégué à Alignement_ESG.place_insertions_in_holes
    (logique partagée avec le chemin cassette).

    Args:
        ori_input (str or list): Fichier FASTA ou liste de SeqRecord.
        query_record (SeqRecord): Séquence alignée de référence.

    Returns:
        list of SeqRecord
    """
    if isinstance(ori_input, str):
        ori_records = list(SeqIO.parse(ori_input, "fasta"))
    else:
        ori_records = ori_input

    aligned_query = str(query_record.seq)
    aligned_oris = []

    for ori in ori_records:
        aligned_str, miss_insertions = place_insertions_in_holes(aligned_query, str(ori.seq))
        aligned_oris.append(
            SeqRecord(
                Seq(aligned_str),
                id=ori.id,
                description=ori.description + f" miss_inser={miss_insertions}"
            )
        )

    return aligned_oris

            
def main_align_big_msa(can_ori,alt_ori,can_aligned,alt_aligned,can_gene,alt_gene,seed_can,seed_alt,unified_fasta_to_align):

    # take can and alt ori sequences without ENS and Wb sequences 
    can_ori_records = [rec for rec in SeqIO.parse(can_ori, "fasta") if not (rec.id.startswith("ENS") or rec.id.startswith("WB"))]
    alt_ori_records = [rec for rec in SeqIO.parse(alt_ori, "fasta") if not (rec.id.startswith("ENS") or rec.id.startswith("WB"))]

    #Take the query sequence in seeds (can gene alt gene)
    can_query = next((rec for rec in SeqIO.parse(seed_can, "fasta") if rec.id == can_gene), None)
    alt_query = next((rec for rec in SeqIO.parse(seed_alt, "fasta") if rec.id == alt_gene), None)

    can_aligned_object = align_to_query(can_ori_records, can_query)
    alt_aligned_object = align_to_query(alt_ori_records, alt_query)


                  # Create unified 
    unified_records = can_aligned_object + alt_aligned_object

    with open(unified_fasta_to_align, "w") as unified_handle:
        SeqIO.write(unified_records, unified_handle, "fasta")


    #write the two aligned files and control if they are MSAs 
    with open(can_aligned, "w") as can_handle:
        AlignIO.write(MultipleSeqAlignment(can_aligned_object), can_handle, "fasta")
    with open(alt_aligned, "w") as alt_handle:
        AlignIO.write(MultipleSeqAlignment(alt_aligned_object), alt_handle, "fasta")

    return 
    

    





















            
            






if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Script pour gérer la redistribution.")
    parser.add_argument("gene_name", type=str, help="Répertoire du gène.")
    parser.add_argument("base_dir", type=str, help="Répertoire de base contenant les scripts.")
    parser.add_argument("output_dir", type=str, help="Répertoire de sortie pour les gènes.")
    parser.add_argument("shire_dir", type=str, help="Répertoire de sortie pour les résultats.")
    args = parser.parse_args()

    gene_dir = os.path.join(args.output_dir, args.gene_name, args.shire_dir)


    base_path = os.path.join(gene_dir, "New_alignement/exclusif_paths/")

    #Raw as input alignement from workflow_a3m_transcript.py 

    can_fasta_path = os.path.join(base_path, "CAN_ori.fasta")
    alt_fasta_path = os.path.join(base_path, "ALT_ori.fasta")
    seed_raw_can = os.path.join(base_path, "can_seed_V1.fasta")
    seed_raw_alt = os.path.join(base_path, "alt_seed_V1.fasta")

    #output aligned 
    seed_can_fasta_path = os.path.join(base_path, "seed_CAN.fasta")
    seed_alt_fasta_path = os.path.join(base_path, "seed_ALT.fasta")
    can_aligned_fasta_path = os.path.join(base_path, "CAN_ori_aligned.fasta")
    alt_aligned_fasta_path = os.path.join(base_path, "ALT_ori_aligned.fasta")

    unified_fasta_to_align = os.path.join(base_path, "unified.fasta")

    seed_unified_aligned = os.path.join(base_path, "seed_unified_aligned.fasta")
    seed_unified_aligned_hmm = os.path.join(base_path, "seed_unified_aligned.hmm")


    

    #Read gene_CAN and ALT from ases.txt
    ases_table_path = os.path.join(gene_dir, "ases.txt")
    # read lines with CanonicalPathGenes : and AlternativePathGenes :
    with open(ases_table_path, 'r') as f:
        lines = f.readlines()
        can_line = next(line for line in lines if line.startswith("CanonicalPathGenes:"))
        alt_line = next(line for line in lines if line.startswith("AlternativePathGenes:"))

        can_gene = can_line.split(":")[1].strip()
        alt_gene = alt_line.split(":")[1].strip()



    # harmonisation des seeds : qvq (query-vs-query) remplace MAFFT --6merpair.
    # pour revenir à l'ancien comportement, rappeler align_mafft_seed(...) à la place.
    align_qvq_seed(seed_raw_can,seed_raw_alt,seed_can_fasta_path,seed_alt_fasta_path,base_path,can_gene,alt_gene,seed_unified_aligned, seed_unified_aligned_hmm)

    main_align_big_msa(can_ori=can_fasta_path,
        alt_ori=alt_fasta_path,
        can_aligned=can_aligned_fasta_path,
        alt_aligned=alt_aligned_fasta_path,
        can_gene=can_gene,
        alt_gene=alt_gene,
        seed_can=seed_can_fasta_path,
        seed_alt=seed_alt_fasta_path,
        unified_fasta_to_align=unified_fasta_to_align
    )
  
