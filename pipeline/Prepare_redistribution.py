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

from Alignement_ESG import generate_hmmer






def extract_aligned_sequences_and_ids(alignment_file):
    # Initialiser les variables pour stocker les séquences et les identifiants
    query_seq = ""
    last_template_seq = ""
    query_id = ""
    template_id = ""

    # Ouvrir le fichier d'alignement et parcourir les lignes
    with open(alignment_file, "r") as f:
        query_found = False
        for line in f:
            # Extraire l'ID après le premier '>'
            if line.startswith(">") and not template_id:
                template_id = line.split()[0][1:]  # Extraire l'ID sans le '>'

            # Extraire l'ID de la Query (première occurrence de 'Query')
            if line.startswith("Query") and not query_id:
                query_id = line.split()[1]  # Extraire l'ID près de 'Query'

            # Extraire la première séquence Query (première fois que "Q " apparaît)
            if line.startswith("Q ") and not query_found:
                seq_parts = line.split()
                if len(seq_parts) > 2:  # Vérifier que la ligne contient bien la séquence
                    query_seq = seq_parts[3]  # Prendre la première séquence
                    query_found = True  # On a trouvé la première occurrence de Q

            # Extraire la dernière séquence Template (chaque fois que "T " apparaît)
            if line.startswith("T "):
                seq_parts = line.split()
                if len(seq_parts) > 2:  # Vérifier que la ligne contient bien la séquence
                    last_template_seq = seq_parts[3]  # Mise à jour à chaque ligne T

    # Retourner l'ID de la Query, l'ID du Template, la première séquence Query et la dernière séquence Template
    return query_id, template_id, query_seq, last_template_seq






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


def align_hmm_profiles(hmm1_file, hmm2_file, output_aln_file):
    cmd = f"hhalign -i {hmm1_file} -t {hmm2_file} -o {output_aln_file} -v 0"
    subprocess.run(cmd, shell=True, check=True)



def align_sequences_with_mafft(input_fasta, output_fasta):
    """
    Aligne les séquences en utilisant MAFFT.
    """
    #cmd = f"mafft --6merpair --op 10 --ep 1 {input_fasta} > {output_fasta}"

    cmd = f"mafft --6merpair {input_fasta} > {output_fasta}"
    subprocess.run(cmd, shell=True, check=True)
    print(f"Alignement sauvegardé dans {output_fasta}")




def align_mafft_seed(seed_raw_can,seed_raw_alt,seed_can_fasta_path,seed_alt_fasta_path,base_path,can_gene,alt_gene,seed_aligned,seed_aligned_hmm,hmm_can,hmm_alt) :

    # If hmm_can,hmm_alt are given we align both profil
    if hmm_can and hmm_alt:
        hmm_ali  = os.path.join(base_path, "hmm_alignment.a3m")
        align_hmm_profiles(hmm_can, hmm_alt,hmm_ali )
        print("Alignement des profils HMM effectué.")
        ID1, ID2, aligned_consensus1, aligned_consensus2 = extract_aligned_sequences_and_ids(hmm_ali)

        if not aligned_consensus1 and not aligned_consensus2:
            print("Not possible to align the two events")

            shutil.copy(seed_raw_can, seed_can_fasta_path)
            shutil.copy(seed_raw_alt, seed_alt_fasta_path)

            return 
        
        else : 
            #
            print("Alignement with MAFFT")
            #clean the two MSAs 
            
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

            generate_hmmer(seed_aligned, seed_aligned_hmm)
      
            return 
        
def align_to_query(ori_input, query_record):
    """
    Réaligne les séquences ori à la séquence query alignée,
    en insérant les gaps aux bons endroits selon des règles précises.

    - Les insertions en minuscules ne comblent que les gaps internes.
    - Jusqu’à 3 lettres max sont insérées dans une zone de gap.
    - Les surplus sont supprimés et comptés dans "miss_inser".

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
        ori_seq = str(ori.seq)
        aligned_seq = []
        miss_insertions = 0
        ori_index = 0
        q_index = 0

        while q_index < len(aligned_query):
            if aligned_query[q_index] != '-':
                # On saute les éventuelles insertions avant l'AA
                while ori_index < len(ori_seq) and ori_seq[ori_index].islower():
                    miss_insertions += 1
                    ori_index += 1

                if ori_index < len(ori_seq):
                    aligned_seq.append(ori_seq[ori_index])
                    ori_index += 1
                else:
                    aligned_seq.append('-')
                q_index += 1

            else:
                # Zone de gaps dans la query : on compte leur longueur
                gap_start = q_index
                while q_index < len(aligned_query) and aligned_query[q_index] == '-':
                    q_index += 1
                gap_len = q_index - gap_start

                inserted = []
                while ori_index < len(ori_seq) and ori_seq[ori_index].islower():
                    inserted.append(ori_seq[ori_index])
                    ori_index += 1

                if len(inserted) <= gap_len:
                    # On met les insertions + des '-' si besoin
                    aligned_seq.extend(inserted)
                    aligned_seq.extend(['-'] * (gap_len - len(inserted)))
                else:
                    # Trop d'inserts → on en garde que les premiers
                    aligned_seq.extend(inserted[:gap_len])
                    miss_insertions += len(inserted) - gap_len

        # Padding éventuel
        if len(aligned_seq) < len(aligned_query):
            aligned_seq += ['-'] * (len(aligned_query) - len(aligned_seq))

        aligned_oris.append(
            SeqRecord(
                Seq("".join(aligned_seq)),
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

    #Input HMM 
    can_hmm_path = os.path.join(base_path, "can_event.hmm")
    alt_hmm_path = os.path.join(base_path, "alt_event.hmm")

    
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



    align_mafft_seed(seed_raw_can,seed_raw_alt,seed_can_fasta_path,seed_alt_fasta_path,base_path,can_gene,alt_gene,seed_unified_aligned, seed_unified_aligned_hmm,hmm_can = can_hmm_path ,hmm_alt = alt_hmm_path)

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
  