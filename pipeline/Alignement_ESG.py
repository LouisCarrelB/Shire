from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd
import glob
import re 
import os
import subprocess
from io import StringIO
import sys
import shutil
import math 
import csv 
from collections import defaultdict
import tempfile
from tqdm import tqdm 
import json
import numpy as np
from scipy.special import rel_entr
from Bio.Align import MultipleSeqAlignment
import requests
import argparse
import logomaker as lm
import warnings

import matplotlib.pyplot as plt

from Redistribution import cons_hmm,compute_e_value_with_hmmer,generate_hmmer,align_cons_to_msa,compute_e_value_for_Ensembl,consensus_from_msa,filtered_msa
from event_status import catch_crashes, write_failure
from MSA_entropy_plot import calculate_gap_proportion, create_msa_logo_colored



def generate_hmm_profile(msa_file, hmm_file):
    ''' Generate a HMM profile from a MSA file using HHblits'''
    cmd = f"hhmake -i {msa_file} -o {hmm_file}"
    subprocess.run(cmd, shell=True, check=True)



def calculate_presence_matrix(alignment, position_weights):
    ''' Calculate the presence matrix for the given alignment and position weights.'''
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'  # Liste des 20 acides aminés standards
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
                    presence_matrix[i, pos] *= 100 ** position_weights[pos]
                else:
                    presence_matrix[i, pos] *= 1  # Si aucune information de poids, multiplier par 1 (ne change rien)

    return presence_matrix


def _intermediate_output_path(base_path: str, suffix: str) -> str:
    """Return a new path by injecting `suffix` before the file extension."""
    base, ext = os.path.splitext(base_path)
    if not ext:
        return f"{base_path}_{suffix}"
    return f"{base}_{suffix}{ext}"






def align_sequences_gaps(sequence_modele, sequence_a_modifier):
    """
    "Projette" la séquence_a_modifier sur la structure en gaps de sequence_modele.

    """

    seq_model = str(sequence_modele)
    seq_to_modify = str(sequence_a_modifier).replace('-', 'n')

    non_gap_count = sum(1 for char in seq_model if char != '-')
    

    if len(seq_to_modify) < non_gap_count:
        seq_to_modify += '-' * (non_gap_count - len(seq_to_modify))
    
   
    new_seq = ""
    index = 0  
    for char in seq_model:
        if char == '-':
           
            new_seq += '-'
        else:
            
            if index < len(seq_to_modify):
                new_seq += seq_to_modify[index]
                index += 1
            else:
              
                new_seq += '-'
    
   
    new_seq = new_seq.replace('n', '-')
    
    from Bio.Seq import Seq
    return Seq(new_seq)




def match_coordinates_and_ids(coordinates_list, id_dict):
    '''Associe les coordonnées des exons avec leurs identifiants.'''
    matched_dict = {}

    for coord in coordinates_list:
        exon_id = id_dict.get(coord[0])
        if exon_id:
            matched_dict[exon_id] = {'start': coord[1], 'end': coord[2]}

    return matched_dict



def copier_si_inexistant(source, cible):
    '''Copie les éléments du répertoire source vers le 
    répertoire cible s'ils n'existent pas déjà dans ce dernier.'''
    if not os.path.exists(cible):
        os.makedirs(cible)

    for element in os.listdir(source):
        chemin_source = os.path.join(source, element)
        chemin_cible = os.path.join(cible, element)

        if not os.path.exists(chemin_cible):
            shutil.copy(chemin_source, chemin_cible)
            

            
def gap(chaine, start, stop):
    '''Ajuste les positions de début et de fin en tenant compte des gaps 
    avant le premier acide aminé et après le dernier, sans considérer ceux du milieu.'''
    first_aa_index = next(i for i, char in enumerate(chaine) if char != '-')
    last_aa_index = len(chaine) - 1 - next(i for i, char in enumerate(reversed(chaine)) if char != '-')
    nb_tirets_avant = first_aa_index
    nb_tirets_apres = len(chaine) - 1 - last_aa_index
    start -= nb_tirets_avant
    stop += nb_tirets_apres
    return start, stop

def take_out_dupli(seq):
    '''Supprime les lettres minuscules et les tirets d'une séquence.'''
    new_seq = Seq(''.join(char for char in seq if char.isupper() or char == '-'))
    return new_seq




#deal with insertions
def deal_with_insertions(sequence, exon_start, exon_end):
    """
    Adjust the exon_start and exon_end positions based on the sequence length.
    This function assumes that the sequence is aligned and may contain gaps.
    """
    # Remove gaps from the sequence
    sequence
    
    # Calculate the new exon_start and exon_end based on the non-gap sequence length
    new_exon_start = exon_start - 1  # Convert to zero-based index
    new_exon_end = exon_end - 1  # Convert to zero-based index
    
    return new_exon_start, new_exon_end


def extract_region_with_insertions(seq, start, end):
    """
    Extrait une région de la séquence en tenant compte uniquement des lettres majuscules pour les positions,
    mais conserve les lettres minuscules (insertions) qui se trouvent entre les majuscules.
    
    Args:
    - seq (str ou Seq): séquence à analyser (ex: A3M)
    - start (int): position de départ (1-based, sur les majuscules uniquement)
    - end (int): position de fin (1-based, inclusif, sur les majuscules uniquement)

    Returns:
    - str: séquence extraite (tout en majuscules)
    """
    seq = str(seq)
    region = ""
    upper_count = 0
    in_region = False

    for char in seq:
        if char.isupper():
            upper_count += 1
            if upper_count == start:
                in_region = True
            if in_region:
                region += char
            if upper_count == end:
                in_region = False
        elif in_region:
            region += char  # On ajoute les insertions en minuscules

    return region.upper()


def place_insertions_in_holes(model, region):
    """
    Loge les insertions (caractères minuscules de `region`) dans les trous ('-')
    de `model`, de gauche à droite. Logique partagée par le chemin MEX
    (Prepare_redistribution.align_to_query) et le chemin cassette (adding_sequences).

    - Une insertion ne comble qu'un trou interne du modèle ; si elle déborde
      (plus d'insertions que la largeur du trou, ou pas de trou du tout), le
      surplus est jeté et compté dans `miss`.
    - Les caractères sont ajoutés tels quels (casse préservée), afin de reproduire
      à l'identique le comportement MEX existant.

    Args:
        model (str|Seq): ligne de référence alignée ('-' = trou).
        region (str|Seq): région extraite (MAJ = match, '-' = délétion,
                          minuscules = insertions).

    Returns:
        (str, int): séquence projetée (longueur == len(model)) et nombre
                    d'insertions non logées (miss_inser).
    """
    model, region = str(model), str(region)
    out, ri, miss, i = [], 0, 0, 0
    while i < len(model):
        if model[i] != '-':                         # position match
            while ri < len(region) and region[ri].islower():
                miss += 1; ri += 1                  # insertion hors trou -> jetée + comptée
            if ri < len(region):
                out.append(region[ri]); ri += 1
            else:
                out.append('-')
            i += 1
        else:                                        # zone de trous -> on y loge les insertions
            g0 = i
            while i < len(model) and model[i] == '-':
                i += 1
            gap_len = i - g0
            ins = []
            while ri < len(region) and region[ri].islower():
                ins.append(region[ri]); ri += 1
            if len(ins) <= gap_len:
                out += ins + ['-'] * (gap_len - len(ins))
            else:
                out += ins[:gap_len]
                miss += len(ins) - gap_len
    return ''.join(out), miss


def extract_raw_region_with_insertions(seq_query, start, end):
    """
    Extrait du A3M la région brute allant de la iᵉ à la jᵉ majuscule (1-based),
    mais en comptant les `-` comme des positions valides (contrairement aux minuscules).
    Conserve tous les caractères (majuscules, minuscules, gaps) entre ces bornes.

    Args:
        seq_query (str or Seq): séquence A3M.
        start (int): position de départ (1-based, en comptant majuscules et '-').
        end (int): position de fin (1-based, en comptant majuscules et '-').

    Returns:
        Seq: sous-séquence brute extraite.
        int: nombre de minuscules (insertions) dans la région.
    """
    raw = str(seq_query)
    valid_pos = [i for i, c in enumerate(raw) if not c.islower()]  # garde MAJ et '-'

    total_valid = len(valid_pos)
    expected_len = max(0, end - start + 1)

    # Si start out of bounds
    if start < 1 or start > total_valid:
        return Seq('-' * expected_len), 0

    end_eff = min(end, total_valid)
    missing_end = end - end_eff

    i0 = valid_pos[start - 1]
    i1 = valid_pos[end_eff - 1]

    segment = raw[i0:i1 + 1]
    if missing_end > 0:
        segment += '-' * missing_end

    n_insertions = sum(1 for c in segment if c.islower())

    return Seq(segment), n_insertions


def filter_alignment_by_reference_file(
    input_fasta: str,
    output_fasta: str,
    gene_id: str,
    gap_threshold: float = 0.70,
    fmt: str = "fasta",
    verbose: bool = True,
    realign: bool = False,
    filter_gap_sequences: bool = False,
    gap_sequence_threshold: float = 0.70,
):
    """
    Load an alignment from FASTA, remove columns that are highly gapped
    (> gap_threshold) *and* where the reference sequence (gene_id) has a gap,
    optionally realign sequences to minimize gaps, optionally remove sequences
    that are mostly gaps, then save the filtered alignment to FASTA.

    Args:
        input_fasta: Path to the input alignment (FASTA).
        output_fasta: Path to write the filtered alignment (FASTA).
        gene_id: ID of the reference sequence (must match a SeqRecord.id).
        gap_threshold: Fraction of gaps beyond which a column is removed
                       (e.g., 0.98 = drop columns with >98% gaps AND ref is gap).
        fmt: BioPython read/write format (default "fasta").
        verbose: Print a short summary.
        realign: If True, realign sequences relative to the reference to minimize gaps.
        filter_gap_sequences: If True, drop sequences whose gap fraction exceeds
                              gap_sequence_threshold (reference is always kept).
        gap_sequence_threshold: Maximum allowed fraction of gaps when filtering sequences.

    Raises:
        ValueError: if gene_id is not found, or alignment is empty.
    """
    print(f"[filter_alignment_by_reference_file] Loading {input_fasta}, filtering with reference '{gene_id}'...")
    # 1) Read alignment
    msa = AlignIO.read(input_fasta, fmt)
    if len(msa) == 0 or msa.get_alignment_length() == 0:
        raise ValueError("[filter_alignment_by_reference_file] Empty alignment.")

    # 2) Locate reference sequence
    ref_idx = None
    for i, rec in enumerate(msa):
        if rec.id == gene_id:
            ref_idx = i
            break
    if ref_idx is None:
        ids = ", ".join(rec.id for rec in msa[:10])
        raise ValueError(
            f"[filter_alignment_by_reference_file] Reference '{gene_id}' not found in alignment. "
            f"First IDs seen: {ids}{' ...' if len(msa) > 10 else ''}"
        )

    working_alignment = msa

    if realign and len(working_alignment) > 1:
        with tempfile.NamedTemporaryFile(mode="w+", suffix=".fasta", delete=False) as tmp_in:
            tmp_in_path = tmp_in.name
            SeqIO.write(working_alignment, tmp_in_path, "fasta")
        try:
            cmd = [
                "mafft",
                "--anysymbol",
                "--thread", "1",
                "--op", "5",
                "--ep", "0.01",
                tmp_in_path,
            ]
            result = subprocess.run(cmd, text=True, capture_output=True, check=True)
        except subprocess.CalledProcessError as e:
            raise RuntimeError(
                f"[filter_alignment_by_reference_file] MAFFT failed:\n{e.stderr.strip()}"
            ) from e
        finally:
            os.unlink(tmp_in_path)

        working_alignment = AlignIO.read(StringIO(result.stdout), "fasta")
        intermediate_path = _intermediate_output_path(output_fasta, "after_ali")
        AlignIO.write(working_alignment, intermediate_path, fmt)
        if verbose:
            print(
                "[filter_alignment_by_reference_file] "
                f"Saved intermediate realigned alignment: {intermediate_path}"
            )

    aln_len = working_alignment.get_alignment_length()
    nseqs = len(working_alignment)

    arr = np.array([list(str(rec.seq)) for rec in working_alignment], dtype='<U1')

    ref_idx = None
    for i, rec in enumerate(working_alignment):
        if rec.id == gene_id:
            ref_idx = i
            break
    if ref_idx is None:
        raise ValueError(f"[filter_alignment_by_reference_file] Reference '{gene_id}' missing after realignment.")

    keep_cols = []
    removed_cols = []
    for j in range(aln_len):
        col = arr[:, j]
        gap_fraction = np.count_nonzero(col == '-') / nseqs
        ref_gap = (arr[ref_idx, j] == '-')
        if gap_fraction > gap_threshold and ref_gap:
            removed_cols.append(j)
        else:
            keep_cols.append(j)

    filtered_records = []
    if keep_cols:
        for i, rec in enumerate(working_alignment):
            new_seq = ''.join(arr[i, keep_cols])
            filtered_records.append(
                SeqRecord(
                    Seq(new_seq),
                    id=rec.id,
                    name=rec.name,
                    description=rec.description,
                    annotations=rec.annotations.copy() if rec.annotations else {},
                )
            )
    else:
        for rec in working_alignment:
            filtered_records.append(
                SeqRecord(
                    Seq(""),
                    id=rec.id,
                    name=rec.name,
                    description=rec.description,
                    annotations=rec.annotations.copy() if rec.annotations else {},
                )
            )

    filtered = MultipleSeqAlignment(filtered_records)

    if filter_gap_sequences and len(filtered) > 0:
        kept_records = []
        for rec in filtered:
            seq_str = str(rec.seq)
            if not seq_str:
                continue
            gap_fraction = seq_str.count("-") / len(seq_str)
            if rec.id == gene_id or gap_fraction <= gap_sequence_threshold:
                kept_records.append(rec)
        if kept_records:
            filtered = MultipleSeqAlignment(kept_records)

    # 6) Write output
    AlignIO.write(filtered, output_fasta, fmt)

    # 7) Verbose summary
    if verbose:
        removed = len(removed_cols)
        kept = len(keep_cols)
        pct_removed = 100 * removed / aln_len if aln_len > 0 else 0.0
        print(
            f"[filter_alignment_by_reference_file] Removed {removed} / {aln_len} columns "
            f"({pct_removed:.1f}%). Final length: {kept}. "
            f"Saved: {output_fasta}"
        )



def adding_sequences(
    sequences_a3m,
    sequences_msa,
    exon_start,
    exon_end,
    GAP,
    IDENTITY,
    output_msa,
    nbr_seq,
    gene_id,
    hmm_profile_seed=None,
    info_filtr=None,
    path_label=None,
    seed_ali=None,
    filter_threshold=0.0,
    cassette=False,
    exon_start_not_extand=None,
    exon_end_not_extand=None,
    sequences_not_extanded=None,
    keep_insertions=False,
):
    if cassette:
        first_sequence_msa = None
        for seq_record in sequences_msa:
            if seq_record.id == gene_id:
                first_sequence_msa = seq_record.seq
                break

        first_sequence_msa_not_extanded = None
        if (
            exon_start_not_extand is not None
            and exon_end_not_extand is not None
            and sequences_not_extanded is not None
        ):
            for seq_record in sequences_not_extanded:
                if seq_record.id == gene_id:
                    first_sequence_msa_not_extanded = seq_record.seq
                    break
        msa_deletion = []
        sequence_msa_ori = sequences_msa
        sequences_full = []
        non_taken = []
        for sequence_a3m in sequences_a3m:
            selected_sequence_with_gaps, n_ins = extract_raw_region_with_insertions(
                sequence_a3m.seq, exon_start, exon_end
            )
            # On loge les insertions dans les trous de la référence (comme MEX) au lieu
            # de les jeter : miss = surplus réellement non logé (= nouveau miss_inser).
            projected, miss = place_insertions_in_holes(
                first_sequence_msa, selected_sequence_with_gaps
            )
            selected_sequence = Seq(projected.upper())

            if exon_start_not_extand is not None and exon_end_not_extand is not None:
                selected_sequence_del = take_out_dupli(sequence_a3m.seq)[
                    exon_start_not_extand - 1:exon_end_not_extand
                ]
                selected_sequence_del = align_sequences_gaps(
                    first_sequence_msa_not_extanded, selected_sequence_del
                )
            else:
                selected_sequence_del = selected_sequence

            if len(selected_sequence) > 0:
                percentage_gap_del = (selected_sequence_del.count("-") / len(selected_sequence_del)) * 100
                if percentage_gap_del <= GAP:
                    selected_record = SeqRecord(
                        selected_sequence,
                        id=sequence_a3m.id,
                        description=sequence_a3m.description
                        + f" insertions={n_ins}"
                        + f" miss_inser={miss}",
                    )
                    selected_record_full = SeqRecord(
                        selected_sequence_with_gaps,
                        id=sequence_a3m.id,
                        description=sequence_a3m.description
                        + f" insertions={n_ins}"
                        + f" miss_inser={n_ins}",
                    )
                    sequences_msa.append(selected_record)
                    sequences_full.append(selected_record_full)
                else:
                    selected_record = SeqRecord(
                        selected_sequence_del,
                        id=sequence_a3m.id,
                        description=sequence_a3m.description
                        + f" insertions={n_ins}"
                        + f" miss_inser={n_ins}",
                    )
                    msa_deletion.append(selected_record)
                    non_taken.append(selected_record)
            else:
                continue

        if hmm_profile_seed is not None:
            output_dir = os.path.dirname(output_msa) or "."
            if info_filtr is None:
                info_filtr = os.path.join(output_dir, "info_filtr.txt")
            if path_label is None:
                path_label = output_msa
            if seed_ali is None:
                seed_ali = sequences_msa
            filtered, annotated = filtered_msa(
                sequences_msa,
                filter_threshold,
                hmm_profile_seed,
                output_dir,
                seed_ali,
                info_filtr,
                path_label,
            )
            sequences_msa = annotated
            filtered_ids = {r.id for r in filtered}
            non_taken += [r for r in annotated if r.id not in filtered_ids]

        SeqIO.write(sequences_msa, output_msa, "fasta")
        SeqIO.write(
            msa_deletion,
            os.path.join(os.path.dirname(output_msa), "msa_s_exon_deletion_raw.fasta"),
            "fasta",
        )
        SeqIO.write(
            sequences_full,
            os.path.join(os.path.dirname(output_msa), "msa_s_exon_EVENT_with_insert.fasta"),
            "fasta",
        )
        SeqIO.write(
            non_taken,
            os.path.join(os.path.dirname(output_msa), "msa_s_exon_NON_TAKEN.fasta"),
            "fasta",
        )
        return

    first_sequence_msa = None
    for seq_record in sequences_msa:
        if seq_record.id == gene_id:
            first_sequence_msa = seq_record.seq
            break

    for sequence_a3m in sequences_a3m:
        region_with_ins, n_ins = extract_raw_region_with_insertions(sequence_a3m.seq, exon_start, exon_end)
        selected_sequence = take_out_dupli(sequence_a3m.seq)[exon_start - 1:exon_end]
        selected_sequence = align_sequences_gaps(first_sequence_msa, selected_sequence)
        # keep_insertions (MEX event): on stocke la région query-relative AVEC les insertions
        # minuscules, pour que align_to_query (REDISTRIB, post-MAFFT) puisse les loger dans les
        # trous de la query. La décision d'appartenance (% gaps) reste sur la version projetée.
        record_seq = region_with_ins if keep_insertions else selected_sequence
        if len(selected_sequence) > 0:
            percentage_gap = (selected_sequence.count("-") / len(selected_sequence)) * 100
            if percentage_gap <= GAP:

                # If an hmm profile is provided, use it to calculate the e-value
                #calculate from HMM
                if hmm_profile_seed is None:
                    # Use only the query sequence for identity
                    e_val = compute_e_value_for_Ensembl(selected_sequence, sequences_msa)
                    selected_record = SeqRecord(
                        record_seq,
                        id=sequence_a3m.id,
                        description=sequence_a3m.description + f" Evalue={e_val}" + f" insertions={n_ins}",
                    )
                else:
                    selected_record = SeqRecord(
                        record_seq,
                        id=sequence_a3m.id,
                        description=sequence_a3m.description + f" insertions={n_ins}",
                    )

                sequences_msa.append(selected_record)
        else:
            continue
    if hmm_profile_seed is not None:
        output_dir = os.path.dirname(output_msa) or "."
        if info_filtr is None:
            info_filtr = os.path.join(output_dir, "info_filtr.txt")
        if path_label is None:
            path_label = output_msa
        if seed_ali is None:
            seed_ali = sequences_msa
        _, annotated = filtered_msa(
            sequences_msa,
            filter_threshold,
            hmm_profile_seed,
            output_dir,
            seed_ali,
            info_filtr,
            path_label,
        )
        sequences_msa = annotated

    SeqIO.write(sequences_msa, output_msa, "fasta")


def verify_exon(exon_id, query_transcript_id, s_exon_table_path):
    ''' Vérifie si une séquence d'exon est présente dans le fichier CSV.'''
    s_exon_table = pd.read_csv(s_exon_table_path, keep_default_na=False, na_values=[''])
    matching_rows = s_exon_table[(s_exon_table['S_exonID'] == exon_id) & (s_exon_table['TranscriptIDCluster'] == query_transcript_id)]
    if len(matching_rows) == 0:
        # Aucune ligne correspondante trouvée, retourner False
        return False
    else:
        # Au moins une ligne correspondante trouvée, vérifier si S_exon_Sequence est vide
        for index, row in matching_rows.iterrows():
            if pd.isna(row['S_exon_Sequence']):
                # La case est vide, retourner False
                return False
        # Aucune case vide trouvée, retourner True
        return True



def update_record_description(record, pA, pB):
    if record.description:
        description_parts = record.description.split(" ")
        # Recherche des indices pour pA et pB s'ils existent déjà
        pA_index = next((i for i, part in enumerate(description_parts) if part.startswith('pA=')), -1)
        pB_index = next((i for i, part in enumerate(description_parts) if part.startswith('pB=')), -1)
        
        # Mise à jour ou ajout de pA
        if pA_index != -1:
            description_parts[pA_index] = f"pA={pA:.4f}"
        else:
            description_parts.append(f"pA={pA:.4f}")
        
        # Mise à jour ou ajout de pB
        if pB_index != -1:
            description_parts[pB_index] = f"pB={pB:.4f}"
        else:
            description_parts.append(f"pB={pB:.4f}")
    else:
        # Crée une nouvelle description si aucune n'existe
        description_parts = [f"pA={pA:.4f}", f"pB={pB:.4f}"]

    # Reconstruction de la description
    record.description = " ".join(description_parts)




def build_gene_dict(csv_file, target_gene_id, target_transcript_id, exon_data):
    """
        Builds a dictionary of exons for a specific gene and transcript with start and end positions 
    based on protein sequence lengths.

    Parameters:
    -----------
    csv_file : str
        Path to the CSV file containing gene, transcript, and exon data.
    target_gene_id : str
        The ID of the gene for which to extract exon information.
    target_transcript_id : str
        The ID of the transcript for which to extract exon information.
    exon_data : list or str
        A list or string containing exon IDs in the format 'exon1/exon2/.../start/stop'.
        The 'start' and 'stop' values are ignored during processing.

    Returns:
    --------
    dict
        A dictionary where keys are exon IDs and values are dictionaries with 'start' and 'end' 
        positions for each exon. The start and end positions are calculated based on the 
        lengths of the corresponding protein sequences.
    """
    df = pd.read_csv(csv_file, na_filter=False,  dtype=str)
    df_filtered = df[(df['GeneID'] == target_gene_id) & (df['TranscriptIDCluster'] == target_transcript_id)]
    exon_list = exon_data[0].split('/')
    exon_list = [exon for exon in exon_list if exon not in ['start', 'stop']]
    start_position = 1
    results = []
    
    for exon_id in exon_list:
        matching_rows = df_filtered[df_filtered['S_exonID'] == exon_id]
        
        if not matching_rows.empty:
            # Prendre la première ligne correspondante (s'il y a plusieurs lignes pour le même exon ID)
            row = matching_rows.iloc[0]
            
            # Calculer le end en fonction de la longueur de la séquence protéique
            protein_sequence = row['S_exon_Sequence']
            end_position = start_position + len(protein_sequence) - 1
            
            # Ajouter les résultats dans la liste
            results.append({
                'Key': exon_id,
                'Value': {'start': start_position, 'end': end_position}
            })
            
            # Mettre à jour la position de départ pour le prochain exon
            start_position = end_position + 1
    
    # Convertir la liste de résultats en un dictionnaire
    result_dict = {item['Key']: item['Value'] for item in results}
    
    return result_dict   








def cut_concatenated_fasta(input_fasta,
                           exon_ids_not_extanded,
                           exon_ids_extended,
                           exon_coordinates_transcript,
                           gene_id,
                           cut_extand):
    '''
    On cut le MSA concatené on doit garder le exon_ids_not_extanded et on coupe à droite et à gauche selon cut_extand à savoir que gene_id est la séquence référente si elle est gappé sur ces positions il ne faut prendre ces gaps en compte 
    '''
    try:
        cut_extand = max(0, int(cut_extand))
    except (TypeError, ValueError):
        cut_extand = 0

    if not exon_ids_not_extanded or not exon_ids_extended:
        return

    if not os.path.isfile(input_fasta):
        return

    records = list(SeqIO.parse(input_fasta, "fasta"))
    if not records:
        return

    def match_reference(target_id):
        for rec in records:
            if rec.id == target_id or rec.id.split()[0] == target_id:
                return rec
            if target_id in rec.description:
                return rec
        return None

    ref_record = match_reference(gene_id)
    if ref_record is None:
        return

    ref_seq = str(ref_record.seq)
    residue_columns = [idx for idx, char in enumerate(ref_seq) if char != '-']
    if not residue_columns:
        return

    def exon_length(exon_id):
        data = exon_coordinates_transcript.get(exon_id, {})
        try:
            start = int(data.get("start"))
            end = int(data.get("end"))
        except (TypeError, ValueError):
            return 0
        return max(0, end - start + 1)

    exon_lengths = {}
    for exon in exon_ids_extended:
        length = exon_length(exon)
        exon_lengths[exon] = length

    try:
        start_idx = exon_ids_extended.index(exon_ids_not_extanded[0])
        end_idx = exon_ids_extended.index(exon_ids_not_extanded[-1])
    except ValueError:
        return

    if start_idx > end_idx:
        start_idx, end_idx = end_idx, start_idx

    residues_before = sum(exon_lengths.get(ex, 0) for ex in exon_ids_extended[:start_idx])
    region_residues = sum(exon_lengths.get(ex, 0) for ex in exon_ids_not_extanded)

    if region_residues <= 0:
        return

    total_res = len(residue_columns)
    region_start_res = max(1, residues_before + 1 - cut_extand)
    region_end_res = min(total_res, residues_before + region_residues + cut_extand)

    # Record the residues actually added on each side (may be < cut_extand at the
    # start/stop boundaries of terminal events) -> picked up by reorganize_outputs.
    left_added = (residues_before + 1) - region_start_res
    right_added = region_end_res - (residues_before + region_residues)
    try:
        with open(os.path.join(os.path.dirname(input_fasta), "flank_info.txt"), "w") as _fh:
            _fh.write(f"exon_len\t{region_residues}\n")
            _fh.write(f"left_added\t{left_added}\n")
            _fh.write(f"right_added\t{right_added}\n")
    except OSError:
        pass

    if region_start_res > region_end_res:
        return

    col_start = residue_columns[region_start_res - 1]
    col_end = residue_columns[region_end_res - 1]

    trimmed_records = []
    for rec in records:
        seq_str = str(rec.seq)
        trimmed_seq = seq_str[col_start:col_end + 1]
        trimmed_records.append(
            SeqRecord(
                Seq(trimmed_seq),
                id=rec.id,
                name=rec.name,
                description=rec.description,
                annotations=rec.annotations.copy() if rec.annotations else {},
            )
        )
 
    SeqIO.write(MultipleSeqAlignment(trimmed_records), input_fasta, "fasta")



def create_msa_from_s_exon_table(s_exon_table_path, exon_id, query_transcrit_id, nouveau_repertoire):
    ''' Create an MSA file from the s_exon_table for the given exon_id and query_transcrit_id '''
    s_exon_table = pd.read_csv(s_exon_table_path, keep_default_na=False, na_values=[''])
    matching_rows = s_exon_table[(s_exon_table['S_exonID'] == exon_id) & (s_exon_table['TranscriptIDCluster'] == query_transcrit_id)]
    sequences = []
    for index, row in matching_rows.iterrows():
        sequence = row['S_exon_Sequence']
        if pd.notna(sequence) and sequence != "":
            #ID of the sequence = GeneID
            record = SeqRecord(Seq(sequence), id=row['GeneID'])
            sequences.append(record)
    msa_path = os.path.join(nouveau_repertoire, f"msa_s_exon_{exon_id}.fasta")
    SeqIO.write(sequences, msa_path, "fasta")
    return sequences


def clamp_position(pos: int, max_protein_len: int) -> int:
                    if max_protein_len > 0:
                        return max(1, min(pos, max_protein_len))
                    return max(1, pos)


def process_transcript(query_gene_id, GAP, IDENTITY, inter_path, msa_directory, path_table_path, nouveau_repertoire,
                       query_transcrit_id, s_exon_table_path, a3m_fichier, exons_id_red, path_type, filter_all, nouveau_repertoire_msa_red, event_type, filter_evalue, epsilon, extand, all_protein_path, cut_extand, min_residues_for_neighbor, filter_bit=None, filter_bit_res=None):
    ''' Process the transcript to get the exon coordinates and the sequences of the exons '''

    info_filtr = os.path.join(nouveau_repertoire, "info_filtr.txt")
    # Make it blank if it exists
    if os.path.exists(info_filtr):
        with open(info_filtr, 'w') as f:
            f.write("")


    path_table = pd.read_csv(path_table_path)

    if not os.path.exists(nouveau_repertoire):
        os.makedirs(nouveau_repertoire)

    chemin_fichier = os.path.join(nouveau_repertoire, "output.txt")
    query_exon_paths = path_table.loc[(path_table['GeneID'] == query_gene_id) & (path_table['TranscriptIDCluster'] == query_transcrit_id), 'Path'].tolist()
    if not os.path.exists(nouveau_repertoire):
        os.makedirs(nouveau_repertoire)

    chemin_fichier = os.path.join(nouveau_repertoire, "output.txt")
    query_exon_paths = path_table.loc[(path_table['GeneID'] == query_gene_id) & (path_table['TranscriptIDCluster'] == query_transcrit_id), 'Path'].tolist()
    exon_coordinates_transcript = build_gene_dict(s_exon_table_path, query_gene_id, query_transcrit_id, query_exon_paths)
    directory_path = os.path.join(inter_path, "inter", query_transcrit_id)
    os.makedirs(directory_path, exist_ok=True)

    csv_file_path = os.path.join(directory_path, "exon_coordinates_transcript.csv")
    exon_coordinates_df = pd.DataFrame(list(exon_coordinates_transcript.items()), columns=['Key', 'Value'])
    exon_coordinates_df.to_csv(csv_file_path, index=False)
    identifiants = []
    for identifiant in query_exon_paths:
        matches = re.findall(r'[^/]+', identifiant)
        identifiants.extend(matches)
    ID_exons_can = list(dict.fromkeys(identifiants))
    list_empty = []
    sequences_a3m = list(SeqIO.parse(a3m_fichier, "fasta"))[1:]
    nbr_seq = len(sequences_a3m)
    exons_msa_dir = os.path.join(nouveau_repertoire, "exons_msa_increased")
    os.makedirs(exons_msa_dir, exist_ok=True)


    _tab = pd.read_csv(s_exon_table_path, usecols=['S_exonID', 'TranscriptIDCluster', 'GeneID', 'S_exon_Sequence'], keep_default_na=False, na_values=[''])
    _tab = _tab[(_tab['GeneID'] == query_gene_id) & (_tab['TranscriptIDCluster'] == query_transcrit_id)]
    empty_exons = set(_tab.loc[_tab['S_exon_Sequence'].isna(), 'S_exonID'])
    # L'event doit etre porte par la requete : sinon les coordonnees n'existent pas.
    event_dir = os.path.dirname(os.path.normpath(inter_path))
    absents = [x for x in exons_id_red if x not in exon_coordinates_transcript]
    if absents:
        write_failure(event_dir, "align", "QUERY_LACKS_EXON",
                      f"query {query_gene_id} {query_transcrit_id} does not carry s-exon(s) {'/'.join(absents)}")
        sys.exit(1)
    # s-exons de longueur nulle : sans residu, ils ne servent ni d'event ni de flanc.
    exons_id_red[:] = [x for x in exons_id_red if x not in empty_exons]
    if not exons_id_red:
        write_failure(event_dir, "align", "EMPTY_EVENT", "every s-exon of the event has a zero-length sequence")
        sys.exit(1)
    core_exons = list(exons_id_red)
    neighbor_groups = compute_group_neighbors(query_exon_paths[0], exons_id_red, exon_coordinates_transcript,min_residues= min_residues_for_neighbor, empty_exons=empty_exons)

    max_protein_len = max(
                    (int(coords.get("end", 0))
                        for coords in exon_coordinates_transcript.values()
                        if isinstance(coords, dict) and coords.get("end") is not None
                    ),
                    default=0,
                )

    donor_absent   = not neighbor_groups["donor"]   or neighbor_groups["donor"]   == ['start']
    acceptor_absent = not neighbor_groups["acceptor"] or neighbor_groups["acceptor"] == ['stop']

    if donor_absent and acceptor_absent:
        extended_exons = exons_id_red
    elif donor_absent:
        extended_exons = exons_id_red + neighbor_groups["acceptor"]
    elif acceptor_absent:
        extended_exons = neighbor_groups["donor"] + exons_id_red
    else:
        extended_exons = neighbor_groups["donor"] + exons_id_red + neighbor_groups["acceptor"]

    #Supprime 'start' and 'stop' si présent
    extended_exons = [exon for exon in extended_exons if exon not in ['start', 'stop']]


    if extand is True:
        # Modify exons_id_red to include neighboring exons
        exons_id_red_not_extand = exons_id_red.copy()
        exons_id_red[:] = extended_exons
    else :
        exons_id_red_not_extand = exons_id_red

    # Les coordonnees viennent du transcrit retenu, les listes de s-exons de la ligne
    # d'ASE : les deux peuvent diverger quand le transcrit designe comme forme presente
    # ne porte pas les s-exons de l'event. Les acces nus en aval levaient alors un
    # KeyError, que l'errorStrategy 'ignore' d'ALIGN_LABEL faisait disparaitre sans
    # laisser le moindre diagnostic. Un seul controle ici couvre tous ces acces.
    _attendus = {exons_id_red[0], exons_id_red[-1],
                 exons_id_red_not_extand[0], exons_id_red_not_extand[-1]}
    _manquants = sorted(e for e in _attendus if e not in exon_coordinates_transcript)
    if _manquants:
        raise SystemExit(
            "[ERROR] s-exon(s) %s of the event are absent from the coordinates of the chosen "
            "transcript: the presence form does not carry the event's own s-exons. "
            "Known s-exons: %s"
            % ("/".join(_manquants), "/".join(sorted(exon_coordinates_transcript))))

    


    if all_protein_path is False:
        ID_exons_can = extended_exons
        print("all_path is not activated, only align neighboor and principal event", ID_exons_can)

    

    for exon_id in ID_exons_can:    
        if exon_id.startswith("0_"):
                print(f"Creating MSA for exon {exon_id} from s_exon_table")
                sequences_msa = create_msa_from_s_exon_table(s_exon_table_path, exon_id, query_transcrit_id, nouveau_repertoire)
                msa_path = os.path.join(msa_directory, f"msa_s_exon_{exon_id}.fasta")
                SeqIO.write(sequences_msa, msa_path, "fasta")



    for exon_id in ID_exons_can:

        msa_ori = os.path.join(msa_directory, f"msa_s_exon_{exon_id}.fasta")
        if not os.path.isfile(msa_ori):
            print(f"MSA file missing for exon {exon_id}: {msa_ori}")
            continue

        print(f"Processing MSA file: {msa_ori}")
        not_empty = verify_exon(exon_id, query_transcrit_id, s_exon_table_path)

        if not not_empty:
            list_empty.append(exon_id)
            continue

        print(f"Processing exon {exon_id}")
        exon_start_init = clamp_position(exon_coordinates_transcript[exon_id]['start'], max_protein_len)
        exon_end_init = clamp_position(exon_coordinates_transcript[exon_id]['end'], max_protein_len)
        sequences_msa = list(SeqIO.parse(msa_ori, "fasta")) 
        if filter_all:
            big_msa = os.path.join(exons_msa_dir,f"msa_s_exon_{exon_id}_no_filtered.fasta")
        else :
            big_msa = os.path.join(exons_msa_dir,f"msa_s_exon_{exon_id}.fasta")   
        hmm_profile_seed = os.path.join(nouveau_repertoire,f"msa_s_exon_{exon_id}.hmm")
        
        if filter_all is not False:
            generate_hmmer(msa_ori, hmm_profile_seed)
            adding_sequences(sequences_a3m, sequences_msa, exon_start_init, exon_end_init, GAP,IDENTITY, big_msa, nbr_seq,query_gene_id,hmm_profile_seed)
        else : 
            adding_sequences(sequences_a3m, sequences_msa, exon_start_init, exon_end_init, GAP,IDENTITY, big_msa, nbr_seq,query_gene_id)


        ####MUT EXCLUSIVE EVENT####
        if exon_id == exons_id_red[0] and event_type == "mut_exclusive":
            print(f"Processing exon {exon_id} for mut_exclusive event")
            input_fasta = os.path.join(nouveau_repertoire, "concatenated_event_base.fasta")
            output_fasta = create_and_filter_concatenated_alignment(
                msa_directory,
                exons_id_red,
                input_fasta,
                os.path.join(nouveau_repertoire, "concatenated_event.fasta"),
                query_gene_id,
                realign=realign_concat,
                filter_gap_sequences=filter_concat,
                gap_sequence_threshold=filter_gap_threshold,
            )

            # Même trim que la branche cassette : on coupe la région étendue (voisins servant à
            # l'alignement) pour ne garder que l'exon différentiel nu +/- cut_extand (3+3).
            # Les cas limites (bords start/stop) sont bornés -> on ajoute le max disponible.
            if extand:
                cut_concatenated_fasta(output_fasta, exons_id_red_not_extand, exons_id_red,
                                       exon_coordinates_transcript, query_gene_id, cut_extand)
                exon_start_init = clamp_position(
                    exon_coordinates_transcript[exons_id_red_not_extand[0]]['start'] - cut_extand, max_protein_len)
                exon_end_final = clamp_position(
                    exon_coordinates_transcript[exons_id_red_not_extand[-1]]['end'] + cut_extand, max_protein_len)
            else:
                exon_end_final = exon_coordinates_transcript[exons_id_red[-1]]['end']
            sequences_msa = list(SeqIO.parse(output_fasta, "fasta"))
            # Créer le profile HMM qui servira dans l'alignement des événements et aussi à choisir une séquence de comparaison
            if path_type == "CAN" : 
                print("generate profil CAN")
                generate_hmmer(output_fasta, os.path.join(nouveau_repertoire_msa_red, "can_seed_hmmer.hmm"))
                # write can_seed_V1.fasta in nouveau_repertoire_msa_red
                
                #get MSAs sequences 
                can_seed_V1 = list(SeqIO.parse(output_fasta, "fasta"))
                out_path = os.path.join(nouveau_repertoire_msa_red, "can_seed_V1.fasta")
                with open(out_path, "w") as out_handle:
                    SeqIO.write(can_seed_V1, out_handle, "fasta")
            
            else :
                print("generate profil ALT")
                generate_hmmer(output_fasta, os.path.join(nouveau_repertoire_msa_red, "alt_seed_hmmer.hmm"))
                # write alt_seed_V1.fasta in nouveau_repertoire_msa_red
                alt_seed_V1 = list(SeqIO.parse(output_fasta, "fasta"))
                out_path = os.path.join(nouveau_repertoire_msa_red, "alt_seed_V1.fasta")
                with open(out_path, "w") as out_handle:
                    SeqIO.write(alt_seed_V1, out_handle, "fasta")

            big_msa_event = os.path.join(nouveau_repertoire,"msa_s_exon_EVENT.fasta") 
            event_hmm = os.path.join(nouveau_repertoire_msa_red, "event.hmm")
            exon_start_init = exon_start_init + epsilon # Décalage expérimental SRC protein for FYN
            exon_end_final = exon_end_final + epsilon # Décalage expérimental SRC protein for FYN

            adding_sequences(sequences_a3m,sequences_msa ,
                            exon_start_init, exon_end_final, GAP, IDENTITY, big_msa_event,
                             nbr_seq, query_gene_id, keep_insertions=True)
            # event.hmm (construit sur msa_s_exon_EVENT) n'est utilisé nulle part en aval ; et
            # msa_s_exon_EVENT contient désormais des insertions (ragged a3m) -> hhmake planterait.
            # On retire donc cette génération morte. Le HMM de scoring MEX reste celui des seeds.


        #### CASSETTE EVENT ####
        elif exon_id == exons_id_red[0] and event_type == "cassette" :


            

            output_fasta = create_and_filter_concatenated_alignment(
                msa_directory,
                exons_id_red,
                os.path.join(nouveau_repertoire, "concatenated_event_base.fasta"),
                os.path.join(nouveau_repertoire, "concatenated_event.fasta"),
                query_gene_id,
                realign=realign_concat,
                filter_gap_sequences=filter_concat,
                gap_sequence_threshold=filter_gap_threshold,
                core_exons=core_exons,
            )
           
            #concatenated_hmm = os.path.join(nouveau_repertoire_msa_red, "can_event.hmm")
            #generate_hmm_profile(output_fasta, concatenated_hmm)
            concatenated_hmm_hmmer = os.path.join(nouveau_repertoire_msa_red, "eventhmmer.hmm")
            generate_hmmer(output_fasta, concatenated_hmm_hmmer)
    
            exon_end_final = exon_coordinates_transcript[exons_id_red[-1]]['end']
            big_msa_event = os.path.join(nouveau_repertoire,"msa_s_exon_cassette_no_filtered.fasta")
            sequences_msa = list(SeqIO.parse(output_fasta, "fasta"))
            # Path for not extanded exon (if extand is True)
            if extand :
                #Take input fasta and create another input fasta 
                cut_concatenated_fasta(output_fasta, exons_id_red_not_extand,exons_id_red,exon_coordinates_transcript,query_gene_id,cut_extand)

                exon_start_init = clamp_position(exon_coordinates_transcript[exons_id_red_not_extand[0]]['start'] - cut_extand, max_protein_len)
                exon_end_final = clamp_position(exon_coordinates_transcript[exons_id_red_not_extand[-1]]['end'] + cut_extand, max_protein_len)
                exon_start_init_not_extand = clamp_position(exon_coordinates_transcript[exons_id_red_not_extand[0]]['start'], max_protein_len)
                exon_end_final_not_extand = clamp_position(exon_coordinates_transcript[exons_id_red_not_extand[-1]]['end'], max_protein_len)

                print(f"Not extanded exon positions: start {exon_start_init_not_extand}, end {exon_end_final_not_extand}")
                print(f"Extanded exon positions: start {exon_start_init}, end {exon_end_final}")

                #generate_hmm_profile(output_fasta, concatenated_hmm)
                generate_hmmer(output_fasta, concatenated_hmm_hmmer, "--fragthresh 1")
                #Create an not extand msa 
                input_fasta_not_extand = os.path.join(nouveau_repertoire, "concatenated_event_base_not_extand.fasta")
                output_fasta_not_extand = create_and_filter_concatenated_alignment(
                    msa_directory,
                    exons_id_red_not_extand,
                    input_fasta_not_extand,
                    os.path.join(nouveau_repertoire, "concatenated_event_not_extand.fasta"),
                    query_gene_id,
                    realign=realign_concat,
                    filter_gap_sequences=filter_concat,
                    gap_sequence_threshold=filter_gap_threshold,
                    core_exons=core_exons,
                )
                concatenated_hmm_not_extand = os.path.join(nouveau_repertoire_msa_red, "event_not_extand.hmm")
                #generate_hmm_profile(output_fasta_not_extand, concatenated_hmm_not_extand)
                generate_hmmer(output_fasta_not_extand, concatenated_hmm_not_extand)
                sequences_msa_not_extand = list(SeqIO.parse(output_fasta_not_extand, "fasta"))


            else : 
                exon_start_init_not_extand = None
                exon_end_final_not_extand = None
                sequences_msa_not_extand = None

            sequences_msa = list(SeqIO.parse(output_fasta, "fasta"))
            adding_sequences(
                sequences_a3m,
                sequences_msa,
                exon_start_init,
                exon_end_final,
                GAP,
                IDENTITY,
                big_msa_event,
                nbr_seq,
                query_gene_id,
                # No hmm_profile_seed here: annotation done once at filtered_msa() call below
                cassette=True,
                exon_start_not_extand=exon_start_init_not_extand,
                exon_end_not_extand=exon_end_final_not_extand,
                sequences_not_extanded=sequences_msa_not_extand,
            )
            

            # Create and info locus file where we put end and start of cassette exon
            info_locus_file = os.path.join(nouveau_repertoire, "info_locus.txt")
            with open(info_locus_file, 'w') as f:
                f.write(f"Start: {exon_start_init}\n")
                f.write(f"End: {exon_end_final}\n")

            hmm_profile_seed = os.path.join(nouveau_repertoire_msa_red, "can_seed_hmmer.hmm")
            ali2 = list(SeqIO.parse(output_fasta, "fasta"))
            # Un gene sans le flanc (ou un bout de l'exon) ne dit rien de ces positions : bord inconnu, pas deletion.
            generate_hmmer(output_fasta, hmm_profile_seed, "--fragthresh 1")
            big_msa_filtered = os.path.join(nouveau_repertoire,"msa_s_exon_EVENT.fasta")
            msa = list(SeqIO.parse(big_msa_event, "fasta"))
          
            #Clean filtration but maybe to remove 
            filter_msa, no_filtered_msa = filtered_msa(msa, filter_evalue, hmm_profile_seed, nouveau_repertoire, output_fasta, info_filtr, "cassette", bit_threshold=filter_bit, bit_res_threshold=filter_bit_res)
            AlignIO.write(MultipleSeqAlignment(filter_msa), big_msa_filtered, "fasta")
            if not filter_msa:
                own = next((re.search(r"e-value=(\S+)", r.description) for r in no_filtered_msa if r.id == query_gene_id), None)
                write_failure(event_dir, "align", "NO_CARRIER",
                              f"no sequence passes --filter_evalue {filter_evalue}; query itself: e-value "
                              f"{own.group(1) if own else 'NA'}, seed {len(ali2)} sequence(s), "
                              f"{len(str(ali2[0].seq).replace('-', '')) if ali2 else 0} aa")
            AlignIO.write(MultipleSeqAlignment(no_filtered_msa), os.path.join(nouveau_repertoire, "msa_s_exon_cassette_no_filtered.fasta"), "fasta")

    #Donor and Acceptor computing 
    # concate and align donor and acceptor
    if donor_absent:
        print("No donor neighbour to concat (absent or start only)")
    else :
        # Remove start from donor if present
        if 'start' in neighbor_groups["donor"]:
            neighbor_groups["donor"].remove('start')

            
        concat_donor_fasta = create_and_filter_concatenated_alignment(
            msa_directory,
            neighbor_groups["donor"],
            os.path.join(nouveau_repertoire, "concatenated_donor_base.fasta"),
            os.path.join(nouveau_repertoire, "concatenated_donor.fasta"),
            query_gene_id,
            realign=realign_concat,
            filter_gap_sequences=filter_concat,
            gap_sequence_threshold=filter_gap_threshold,
        )
        hmm_donor = os.path.join(nouveau_repertoire, "hmm_donor.hmm")
        generate_hmmer(concat_donor_fasta, hmm_donor)
        print("donor adding")
        exon_start_init_donor = clamp_position(exon_coordinates_transcript[neighbor_groups["donor"][0]]['start'], max_protein_len)
        exon_end_init_donor = clamp_position(exon_coordinates_transcript[neighbor_groups["donor"][-1]]['end'], max_protein_len)
        print(exon_start_init_donor, exon_end_init_donor)
        adding_sequences(sequences_a3m, list(SeqIO.parse(concat_donor_fasta, "fasta")), exon_start_init_donor, exon_end_init_donor, GAP, IDENTITY, os.path.join(nouveau_repertoire,"exons_msa_increased","msa_s_exon_donor.fasta"), nbr_seq, query_gene_id,hmm_donor)

    if acceptor_absent:
        print("No acceptor neighbour to concat (absent or stop only)")
    else :
        # Remove stop from acceptor if present
        if 'stop' in neighbor_groups["acceptor"]:
            neighbor_groups["acceptor"].remove('stop')

        concat_acceptor_fasta = create_and_filter_concatenated_alignment(
            msa_directory,
            neighbor_groups["acceptor"],
            os.path.join(nouveau_repertoire, "concatenated_acceptor_base.fasta"),
            os.path.join(nouveau_repertoire, "concatenated_acceptor.fasta"),
            query_gene_id,
            realign=realign_concat,
            filter_gap_sequences=filter_concat,
            gap_sequence_threshold=filter_gap_threshold,
        )
        hmm_acceptor = os.path.join(nouveau_repertoire, "hmm_acceptor.hmm")
        generate_hmmer(concat_acceptor_fasta, hmm_acceptor)
        exon_start_init_acceptor = clamp_position(exon_coordinates_transcript[neighbor_groups["acceptor"][0]]['start'], max_protein_len)
        exon_end_init_acceptor = clamp_position(exon_coordinates_transcript[neighbor_groups["acceptor"][-1]]['end'], max_protein_len)       
        print("acceptor adding")
        print(exon_start_init_acceptor, exon_end_init_acceptor)
        adding_sequences(sequences_a3m, list(SeqIO.parse(concat_acceptor_fasta, "fasta")), exon_start_init_acceptor, exon_end_init_acceptor, GAP, IDENTITY, os.path.join(nouveau_repertoire,"exons_msa_increased","msa_s_exon_acceptor.fasta"), nbr_seq, query_gene_id,hmm_acceptor)   
            

    #copier_si_inexistant(msa_directory, nouveau_repertoire) #copie des msa d'origine
    with open(chemin_fichier, 'w') as fichier:
        fichier.write(f"gene_name: {query_gene_id}\n")
        fichier.write(f"query_transcrit_id: {query_transcrit_id}\n")
        fichier.write(f"GAP: {GAP}\n")
        fichier.write(f"IDENTITY: {IDENTITY}\n")
        fichier.write(f"Canonique s-exons empty : {list_empty}\n")
    return query_exon_paths, exon_coordinates_transcript,exons_id_red_not_extand






def s_exon_augmentation(repertoire, s_exon_table_path):
    output_csv_path = os.path.splitext(s_exon_table_path)[0] + "_a3m.csv"  # Créer le nom de fichier de sortie
    
    with open(s_exon_table_path, 'r') as csvfile:
        reader = csv.DictReader(csvfile)
        fieldnames = reader.fieldnames
        
        with open(output_csv_path, 'w', newline='') as output_csvfile:
            writer = csv.DictWriter(output_csvfile, fieldnames=fieldnames)
            writer.writeheader()
            
            for row in reader:
                writer.writerow(row)
    
    with open(output_csv_path, 'a', newline='') as output_csvfile:
        writer = csv.DictWriter(output_csvfile, fieldnames=fieldnames)
        
        for fichier in os.listdir(repertoire):
            if fichier.endswith(".fasta") and fichier.startswith("msa_s_exon_"):
                chemin_fichier = os.path.join(repertoire, fichier)
                identifiant_exon = fichier.split("_exon_")[1].rstrip(".fasta")
                for record in SeqIO.parse(chemin_fichier, "fasta"):
                    nom_transcrit = record.id.split()[0][0:]

                    if not nom_transcrit.startswith("ENS"):
                        
                        
                        new_row = {
                            'TranscriptIDCluster': nom_transcrit,
                            'GeneID': nom_transcrit,
                            'S_exonID': identifiant_exon,
                        }
                        writer.writerow(new_row)
    return output_csv_path
    

def update_ases_table(dataframe_path, ases_table_path):
    ases_df = pd.read_csv(ases_table_path, nrows=1)
    dataframe = pd.read_csv(dataframe_path)
    alt_path = ases_df['AlternativePath'].iloc[0]
    can_path = ases_df['CanonicalPath'].iloc[0]
    
    def find_gene_ids_with_path(s_exon_path):
        path_segments = s_exon_path.split('/')
        valid_gene_ids = set(dataframe['GeneID'])
        
        for segment in path_segments:
            current_segment_gene_ids = set(dataframe[dataframe['S_exonID'] == segment]['GeneID'])
            valid_gene_ids.intersection_update(current_segment_gene_ids)
        
        filtered_ids = [gene_id for gene_id in valid_gene_ids if not gene_id.startswith('ENS')]
        return '/'.join(filtered_ids)  # Convertir la liste en chaîne formatée
    
    alt_gene_ids = find_gene_ids_with_path(alt_path)
    can_gene_ids = find_gene_ids_with_path(can_path)
    
    common_gene_ids = '/'.join(set(alt_gene_ids.split('/')) & set(can_gene_ids.split('/')))
    
    ases_df['CanonicalPathGenes'] = ases_df.get('CanonicalPathGenes', '') + can_gene_ids
    ases_df['AlternativePathGenes'] = ases_df.get('AlternativePathGenes', '') + alt_gene_ids
    ases_df['CommonGenes'] = ases_df.get('CommonGenes', '') + common_gene_ids
    
    output_path = ases_table_path.replace('ases_table.csv', 'ases_table_a3m.csv')
    ases_df.to_csv(output_path, index=False)

    return alt_gene_ids, can_gene_ids, common_gene_ids





def find_transcript_exons_and_type(ases_txt_path, transcript_id):
    """
    Recherche un transcrit dans le fichier ases.txt et retourne les exons associés et s'il s'agit d'un transcrit CAN ou ALT.
    
    Args:
        ases_txt_path (str): Chemin vers le fichier ases.txt.
        transcript_id (str): L'ID du transcrit à rechercher.
    
    Returns:
        tuple: (path_type, exon_ids) où `path_type` est "CAN" ou "ALT" et `exon_ids` est la liste des exons associés.
               Si le transcrit n'est pas trouvé, retourne (None, None).
    """
    can_transcripts = None
    alt_transcripts = None
    canonical_path = None
    alternative_path = None
    
    try:
        with open(ases_txt_path, 'r') as file:
            for line in file:
                if line.startswith("transcritID_CAN :"):
                    can_transcripts = line.split(":")[1].strip()  
                
                elif line.startswith("transcritID_ALT :"):
                    alt_transcripts = line.split(":")[1].strip()
                
                elif line.startswith("CAN :"):
                    canonical_path = line.split(":")[1].strip().split("/")  # Exons séparés par "/"
                
                elif line.startswith("ALT :"):
                    alternative_path = line.split(":")[1].strip().split("/")  # Exons séparés par "/"
        
        if can_transcripts and transcript_id in can_transcripts:
            return "CAN", canonical_path
        elif alt_transcripts and transcript_id in alt_transcripts:
            return "ALT", alternative_path
        else:
            return None, None  # Transcrit non trouvé

    except FileNotFoundError:
        print(f"Erreur : Le fichier {ases_txt_path} est introuvable.")
        return None, None


def create_concatenated_fasta_seed(msa_dir, exon_ids, output_fasta, core_exons=None, query_gene_id=None):
    """
    Concatène les fichiers MSA exon par exon et crée un fichier FASTA contenant les séquences concaténées.
    
    Args:
        msa_dir (str): Répertoire contenant les fichiers `msa_s_exon_<exon_id>.fasta`.
        exon_ids (list): Liste des exon_ids (chaînes).
        output_fasta (str): Chemin complet pour le fichier FASTA de sortie.
    
    Returns:
        str: Chemin du fichier FASTA concaténé.
    """

    ignored_special = [ex for ex in exon_ids if ex in {"start", "stop"}]
    if ignored_special:
        print(f"Ignoring special exons in concatenation: {ignored_special}")

    filtered_exons = [ex for ex in exon_ids if ex not in {"start", "stop"}]
    file_names = []
    for exon_id in filtered_exons:
        filename = os.path.join(msa_dir, f"msa_s_exon_{exon_id}.fasta")
        if not os.path.isfile(filename):
            print(f"Missing MSA for exon {exon_id}: {filename}")
            continue
        # s-exon de longueur nulle (S_exon_Sequence vide) : thoraxe ecrit un MSA vide.
        # Meme traitement que le fichier absent, sinon AlignIO.read leve
        # "No records found in handle" et l'alignement du label entier echoue.
        if os.path.getsize(filename) == 0:
            print(f"Empty MSA for exon {exon_id} (zero-length s-exon): {filename}")
            continue
        file_names.append(filename)

    if not file_names:
        print("No valid exon MSA files found for concatenation.")
        return None

    alignments = [AlignIO.read(filename, "fasta") for filename in file_names]
    if core_exons:
        noms = [os.path.basename(f)[len("msa_s_exon_"):-len(".fasta")] for f in file_names]
        coeur = [a for n, a in zip(noms, alignments) if n in set(core_exons)]
        if coeur:
            # Un gene porte l'exon s'il a au moins la moitie des residus de la requete. Exiger
            # tous ses s-exons, ou les flancs, viderait la seed des qu'un petit morceau est propre
            # a quelques genes (DIMT1 : 2 aa sur 25, 4 genes gardes sur 195).
            porte, total = {}, 0
            for a in coeur:
                requete = next((str(r.seq) for r in a if r.id == query_gene_id), "")
                cols = [i for i, c in enumerate(requete) if c != "-"]
                total += len(cols)
                for r in a:
                    porte[r.id] = porte.get(r.id, 0) + sum(r.seq[i] != "-" for i in cols)
            garde = {i for i, n in porte.items() if 2 * n >= total}
            print(f"[seed] {len(garde)} genes carry the exon")
            # Tous les porteurs sont gardes : un morceau (ou un flanc) absent devient un gap.
            tables = [({r.id: str(r.seq) for r in a}, a.get_alignment_length()) for a in alignments]
            recs = [SeqRecord(Seq("".join(t.get(i, "-" * L) for t, L in tables)), id=i, description="")
                    for i in sorted(garde)]
            SeqIO.write(MultipleSeqAlignment(recs), output_fasta, "fasta")
            return output_fasta
    common_ids = set(record.id for record in alignments[0])
    for align in alignments[1:]:
        common_ids.intersection_update(set(record.id for record in align))
    filtered_alignments = []
    for align in alignments:
        filtered = [record for record in align if record.id in common_ids]
        filtered_alignments.append(filtered)
    concatenated_records = []
    for records in zip(*filtered_alignments):
        new_seq = "".join(str(record.seq) for record in records)  
        concatenated_records.append(SeqRecord(Seq(new_seq), id=records[0].id, description=""))
    concatenated_alignment = MultipleSeqAlignment(concatenated_records)
    SeqIO.write(concatenated_alignment, output_fasta, "fasta")
    return output_fasta


def create_and_filter_concatenated_alignment(
    msa_dir,
    exon_ids,
    base_fasta,
    output_fasta,
    gene_id,
    realign=False,
    filter_gap_sequences=False,
    gap_sequence_threshold=0.70,
    core_exons=None,
):
    base_seed = create_concatenated_fasta_seed(msa_dir, exon_ids, base_fasta, core_exons=core_exons, query_gene_id=gene_id)
    if base_seed is None:
        return None
    filter_alignment_by_reference_file(
        base_fasta,
        output_fasta,
        gene_id,
        realign=realign,
        filter_gap_sequences=filter_gap_sequences,
        gap_sequence_threshold=gap_sequence_threshold,
    )
    return output_fasta


def get_donor_acceptor_bounds(exon_coordinates_transcript, neighbor_groups):
    donor_group = neighbor_groups.get("donor", [])
    acceptor_group = neighbor_groups.get("acceptor", [])

    if not donor_group or not acceptor_group:
        print("Warning: donor or acceptor group is empty.")
        return None, None, None, None

    donor_start = exon_coordinates_transcript[donor_group[0]]["start"]
    donor_end = exon_coordinates_transcript[donor_group[-1]]["end"]
    acceptor_start = exon_coordinates_transcript[acceptor_group[0]]["start"]
    acceptor_end = exon_coordinates_transcript[acceptor_group[-1]]["end"]

    print("Donor exons:", donor_group, "start:", donor_start, "end:", donor_end)
    print("Acceptor exons:", acceptor_group, "start:", acceptor_start, "end:", acceptor_end)
    return donor_start, donor_end, acceptor_start, acceptor_end


def create_concatenated_fasta(msa_dir, path_type, exon_ids, output_dir):
    """
    Crée un fichier FASTA nommé CAN_ori.fasta ou ALT_ori.fasta en fonction du path_type
    qui concatène les exons_ids extraits à partir des fichiers msa_s_exon_<exon_id>.fasta.
    Si un fichier msa_s_exon_EVENT.fasta est trouvé dans msa_dir, il est utilisé seul 
    comme fichier de sortie.
    
    Args:
        msa_dir (str): Répertoire contenant les fichiers `msa_s_exon_<exon_id>.fasta`.
        path_type (str): Type du chemin ("CAN" ou "ALT") pour nommer le fichier de sortie.
        exon_ids (list): Liste des exon_ids (sous la forme de chaînes).
        output_dir (str): Répertoire où enregistrer le fichier FASTA concaténé.
    
    Returns:
        str: Chemin du fichier FASTA concaténé ou EVENT.
    """
    event_file = os.path.join(msa_dir, "msa_s_exon_EVENT.fasta")

    if os.path.exists(event_file):
        
        output_filename = f"{path_type}_ori.fasta"
        output_filepath = os.path.join(output_dir, output_filename)
        #Non MSA 
        alignments = list(SeqIO.parse(event_file, "fasta"))
        #alignments = AlignIO.read(event_file, "fasta")
        SeqIO.write(alignments, output_filepath, "fasta")


        
        print(f"Fichier EVENT trouvé et utilisé : {output_filepath}")
        return output_filepath
    file_names = [os.path.join(msa_dir, f"msa_s_exon_{exon_id}.fasta") for exon_id in exon_ids]
    alignments = [AlignIO.read(filename, "fasta") for filename in file_names]
    common_ids = set(record.id for record in alignments[0])
    for align in alignments[1:]:
        common_ids.intersection_update(set(record.id for record in align))
    filtered_alignments = []
    for align in alignments:
        filtered = [record for record in align if record.id in common_ids]
        filtered_alignments.append(filtered)
    concatenated_records = []
    for records in zip(*filtered_alignments):
        new_seq = "".join(str(record.seq) for record in records)  
        concatenated_records.append(SeqRecord(Seq(new_seq), id=records[0].id, description=""))
    concatenated_alignment = MultipleSeqAlignment(concatenated_records)
    output_filename = f"{path_type}_ori.fasta"
    output_filepath = os.path.join(output_dir, output_filename)
    AlignIO.write(concatenated_alignment, output_filepath, "fasta")
    print(f"Fichier FASTA concaténé enregistré sous : {output_filepath}")

    return output_filepath


def longprotein(nouveau_repertoire, treshold):
    """
    Reads all filtered MSA files in the given directory matching the pattern 
    "msa_s_exon_*.fasta", excluding those that contain "_no_filtered" in their names.
    It then creates a presence table for exons, where each column corresponds to an exon
    (extracted from the filename) and each row corresponds to a unique sequence ID found across
    these MSA files. A cell is set to:
      - "M" si la séquence est présente avec Evalue <= treshold,
      - "X" si la séquence est présente avec Evalue > treshold,
      - "G" si la séquence est absente pour cet exon.
    
    The resulting DataFrame is saved as "table_presence_exons.csv" in the same directory.

    Args:
        nouveau_repertoire (str): Directory containing the MSA files (e.g., "msa_s_exon_{exon_id}.fasta").
        treshold (float): Seuil sur Evalue pour classer M (<=) ou X (>).

    Returns:
        pd.DataFrame: A DataFrame with sequence IDs as rows and exon IDs as columns.
    """
    all_seq_ids = set()
    exon_presence = {}
    donor_acceptor_evalues = {"donor": {}, "acceptor": {}}

    # Find all MSA files matching the pattern, excluding those with "_no_filtered"
    msa_files = [f for f in glob.glob(os.path.join(nouveau_repertoire,"exons_msa_increased", "msa_s_exon_*.fasta"))
                 if "_no_filtered" not in os.path.basename(f)]
    
    def extract_evalue(description):
        match = re.search(r"\b[eE]-?value=([0-9eE.+-]+)", description or "")
        if not match:
            return None
        try:
            return float(match.group(1))
        except ValueError:
            return None

    # Process each file to extract exon IDs and record sequence IDs.
    for msa_file in msa_files:
        # Extract exon_id using a regular expression.
        match = re.search(r"msa_s_exon_(.*?)\.fasta", os.path.basename(msa_file))
        if not match:
            print(f"Warning: Could not extract exon ID from file {msa_file}")
            continue
        exon_id = match.group(1)
        
        # Parse the FASTA file to get the records.
        try:
            msa_records = list(SeqIO.parse(msa_file, "fasta"))
        except Exception as e:
            print(f"Error reading {msa_file}: {e}")
            msa_records = []
        
        seq_status = {}
        for record in msa_records:
            e_value = extract_evalue(record.description)
            if e_value is None:
                status = "X"
            else:
                status = "M" if e_value <= treshold else "X"
            seq_status[record.id] = status
            all_seq_ids.add(record.id)
            if exon_id in donor_acceptor_evalues:
                donor_acceptor_evalues[exon_id][record.id] = e_value

        exon_presence[exon_id] = seq_status
    
    # Use the unique exon IDs (sorted) as columns and unique sequence IDs (sorted) as rows.
    columns = sorted(exon_presence.keys())
    df = pd.DataFrame("G", index=sorted(all_seq_ids), columns=columns)
    
    # Remplir le statut par exon / séquence.
    for exon_id, seq_map in exon_presence.items():
        for seq_id, status in seq_map.items():
            df.at[seq_id, exon_id] = status

    # Debug: print donor/acceptor e-values and statuses for ALT labels.
    if "donor" in df.columns or "acceptor" in df.columns:
        for seq_id in df.index:
            donor_state = df.at[seq_id, "donor"] if "donor" in df.columns else "X"
            acceptor_state = df.at[seq_id, "acceptor"] if "acceptor" in df.columns else "X"
            if donor_state == "X" and acceptor_state == "X":
                continue


    # Save the resulting table as a CSV file.
    output_csv = os.path.join(nouveau_repertoire, "table_presence_exons.csv")
    df.to_csv(output_csv, index=True)
    print(f"Exon presence table saved in: {output_csv}")
    
    return df



def plot_msa_logo_with_gaps(msa_path, output):
    """
    Génère un plot combiné comprenant :
      - Le logo de séquence d'un MSA (généré à l'aide de logomaker),
      - Un histogramme de la proportion de gaps par position (affiché en dessous).
    L'image est sauvegardée dans le répertoire output_dir.
    
    Args:
        msa_path (str): Chemin vers le fichier MSA (format FASTA).
        output_dir (str): path de l'image générée.
    """
    # Un MSA vide est un resultat possible, pas une erreur : aucune sequence ne
    # survit au filtrage pour certains evenements (exons tres courts). Un logo est
    # une illustration : son absence ne doit jamais interrompre le pipeline.
    if not os.path.exists(msa_path) or os.path.getsize(msa_path) == 0:
        print(f"[WARN] MSA absent ou vide, logo ignore : {msa_path}")
        return
    alignment = list(AlignIO.read(msa_path, "fasta"))
    if not alignment:
        print(f"[WARN] MSA sans sequence, logo ignore : {msa_path}")
        return

    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
    cmap = plt.cm.get_cmap('tab20', len(amino_acids))
    color_dict = {aa: cmap(i) for i, aa in enumerate(amino_acids)}

    msa_df = create_msa_logo_colored(alignment, color_dict)
    if msa_df is None or msa_df.empty:
        print("Aucune donnée valide pour générer le logo.")
        return

    fig, ax = plt.subplots(1, 1, figsize=(12, 5))

    lm.Logo(msa_df, ax=ax, fade_below=0., color_scheme=color_dict)
    ax.set_ylabel("Frequency")

    plt.tight_layout()
    plt.savefig(output)
    plt.close()
    print(f"Logo saved as {output}")


def compute_group_neighbors(query_exon_paths, exons_id_red, exon_coordinates, min_residues=3, empty_exons=()):
    path_list = [ex for ex in query_exon_paths.split('/') if ex]
    exons_set = set(exons_id_red)

    def exon_length(exon_id):
        if exon_id in {"start", "stop"}:
            return 0
        data = exon_coordinates.get(exon_id)
        if not isinstance(data, dict):
            return 0
        try:
            return int(data["end"]) - int(data["start"]) + 1
        except Exception:
            return 0

    indices = [i for i, ex in enumerate(path_list) if ex in exons_set]
    if not indices:
        print("Warning: None of the specified exons were found in the overall path.")
        return {"donor": [], "acceptor": []}

    start = min(indices)
    end = max(indices)

    vides = set(empty_exons or ())
    donor, donor_len = [], 0
    pos = start - 1
    while pos >= 0 and donor_len < min_residues:
        exon = path_list[pos]
        if exon in vides:
            pos -= 1
            continue
        donor.insert(0, exon)
        donor_len += exon_length(exon)
        if exon == "start":
            break
        pos -= 1

    acceptor, acceptor_len = [], 0
    pos = end + 1
    while pos < len(path_list) and acceptor_len < min_residues:
        exon = path_list[pos]
        if exon in vides:
            pos += 1
            continue
        acceptor.append(exon)
        acceptor_len += exon_length(exon)
        if exon == "stop":
            break
        pos += 1

    print(f"[compute_group_neighbors] Donor exons: {donor} (aa={donor_len}), "
          f"Acceptor exons: {acceptor} (aa={acceptor_len})")

    return {"donor": donor, "acceptor": acceptor}





def filter_deletion(long_protein, lvl=2):
    """
    Utilise directement les colonnes 'donor' et 'acceptor' de long_protein
    (valeurs "M", "G", "X") pour labelliser les séquences.
    Retourne (all_labels, filtered_labels) :
      - all_labels     : {ID: label} pour toutes les séquences (y compris ALT_G_G)
      - filtered_labels: {ID: label} filtré selon lvl
          lvl=0 : tout garder
          lvl=1 : exclure ALT_G_G (comportement historique)
          lvl=2 : ne garder que ALT_M_M (défaut)
    """
    all_labels = {}

    for idx, row in long_protein.iterrows():
        donor_state = row.get("donor", "X")
        acceptor_state = row.get("acceptor", "X")

        if pd.isna(donor_state):
            donor_state = "X"
        if pd.isna(acceptor_state):
            acceptor_state = "X"

        label = f"ALT_{donor_state}_{acceptor_state}"
        all_labels[idx] = label

    if lvl == 0:
        filtered_labels = dict(all_labels)
    elif lvl == 1:
        filtered_labels = {k: v for k, v in all_labels.items() if v != "ALT_G_G"}
    else:  # lvl == 2
        filtered_labels = {k: v for k, v in all_labels.items() if v == "ALT_M_M"}

    return all_labels, filtered_labels


def annotate_raw_deletion_msa(all_labels, msa_deletion_raw_path, output_path):
    """
    Écrit une version annotée de msa_s_exon_deletion_raw.fasta avec les labels ALT
    dans les headers (y compris ALT_G_G). Pas de filtrage, pas de gaps synthétiques.
    """
    records = list(SeqIO.parse(msa_deletion_raw_path, "fasta"))
    annotated = []
    for record in records:
        label = all_labels.get(record.id)
        if label:
            rest = record.description[len(record.id):].strip()
            new_desc = f"{label} {rest}".strip() if rest else label
            record.description = f"{record.id} {new_desc}"
            record.name = record.id
        annotated.append(record)
    SeqIO.write(annotated, output_path, "fasta")


def genes_absence_flancs_adjacents(path_table_path, query_gene_id, event_sexons):
    """Genes d'absence derives du path_table : chemins ou les flancs de l'event sont adjacents.

    POURQUOI. L'etape 6 de modifiy_deletion_msa ajoute un enregistrement tout-gap
    par gene de AlternativePathGenes / GeneALT, sans aucun test. Ces listes sont
    construites par inclusion (un gene y entre des qu'il porte TOUS les s-exons du
    chemin, cf. update_ases_table.find_gene_ids_with_path), ce qui est correct quand
    ThorAxe a appareille l'event lui-meme. Mais un micro-exon est un s-exon propre a
    la requete (identifiant en "0_*", jamais regroupe entre especes), donc ThorAxe
    n'a pas de ligne d'event pour lui : la table d'ASE n'offre qu'un mapping au
    s-exon, et la liste de genes qui en sort ne decrit plus la cassette.

    LA REGLE. Un gene ne compte comme absence que s'il porte un chemin ou le s-exon
    flanquant AMONT est IMMEDIATEMENT SUIVI du flanquant AVAL -- donc la forme sautee,
    ancree des deux cotes, exactement l'ancrage que filter_deletion exige pour
    ALT_M_M. Les flancs sont lus sur le gene requete, l'event y etant defini.

    Valide contre ThorAxe : l'adjacence stricte retrouve AlternativePathGenes sur
    72 des 97 events MIC qui ont une ligne cassette pure, et les 13 events sans gene
    retenu sont exactement les 13 ou ThorAxe n'a pas de ligne pure. La lecture
    relachee (flancs presents mais non collees) n'en retrouve que 8 sur 113.

    Retourne (retenus, rejetes, paires_de_flancs). Si les flancs sont introuvables
    sur la requete, retourne (None, set(), set()) : l'appelant doit alors garder le
    comportement par defaut plutot que de vider les absences sur un doute.
    """
    if not path_table_path or not os.path.isfile(path_table_path) or not query_gene_id:
        return None, set(), set()

    chemins = defaultdict(list)
    with open(path_table_path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("GeneID") and row.get("Path"):
                chemins[row["GeneID"]].append(row["Path"].split("/"))

    if query_gene_id not in chemins:
        print(f"[absence-flancs] requete {query_gene_id} absente du path_table -> regle inapplicable")
        return None, set(), set()

    cibles = {str(x) for x in event_sexons if str(x)}

    # Paires (amont, aval) encadrant le bloc de l'event dans les chemins de la requete.
    paires = set()
    for toks in chemins[query_gene_id]:
        idx = [i for i, t in enumerate(toks) if t in cibles]
        if not idx:
            continue
        i0, i1 = min(idx), max(idx)
        if i0 == 0 or i1 == len(toks) - 1:
            continue  # event en bout de chemin : pas de flanc des deux cotes
        paires.add((toks[i0 - 1], toks[i1 + 1]))

    if not paires:
        print(f"[absence-flancs] aucun flanc des deux cotes sur {query_gene_id} -> regle inapplicable")
        return None, set(), set()

    retenus = set()
    for gene, liste in chemins.items():
        for toks in liste:
            if any((toks[i], toks[i + 1]) in paires for i in range(len(toks) - 1)):
                retenus.add(gene)
                break

    return retenus, set(chemins) - retenus, paires


def genes_portant_l_exon(path_table_path, alternative_path, event_sexons):
    """Genes dont les transcrits suivant AlternativePath (a defaut, tous) portent l'exon.

    Une ligne d'ASE peut decrire une jonction situee ailleurs que l'exon : toutes les
    especes ont alors ce chemin, exon compris, et passeraient pour des absences.
    """
    cibles, alt = set(event_sexons), [x for x in (alternative_path or "").split("/") if x]
    if not cibles or not path_table_path or not os.path.isfile(path_table_path):
        return set()
    chemins = defaultdict(list)
    with open(path_table_path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            chemins[row["GeneID"]].append(row["Path"].split("/"))
    porteurs = set()
    for gene, liste in chemins.items():
        suivent = [c for c in liste if any(c[i:i + len(alt)] == alt for i in range(len(c) - len(alt) + 1))] if alt else []
        if all(2 * len(cibles & set(c)) >= len(cibles) for c in suivent or liste):
            porteurs.add(gene)
    return porteurs


def modifiy_deletion_msa(filtered_map, msa_deletion_path, ases_csv_path, ases_txt_path, msa_deletion_path_output,
                         path_table_path=None, query_gene_id=None, event_sexons=None,
                         restrict_adjacent_flanks=False):
    """
    Modifie le fichier MSA (au format FASTA) de deletion en :
      - Retirant les enregistrements dont l'ID figure dans filtered_map.
      - Ajoutant, pour chaque gene ID trouvé dans la ligne du CSV (ases.csv) dont
        les colonnes "CanonicalPath" et "AlternativePath" correspondent aux valeurs extraites
        du fichier texte (ases.txt), un enregistrement dont la séquence est constituée uniquement
        de gaps ('-') et de la même longueur que les autres séquences du MSA.
    
    Paramètres :
      filtered_map (dict)     : Dictionnaire {ID: label} décrivant les IDs à conserver.
      msa_deletion_path (str) : Chemin vers le fichier FASTA du MSA.
      ases_csv_path (str)     : Chemin vers le fichier CSV (ases.csv).
      ases_txt_path (str)     : Chemin vers le fichier texte contenant les chemins.
    
    Retourne :
      Aucun. Le MSA modifié est directement réécrit dans msa_deletion_path.
    """
    # 1. Extraction des valeurs CanonicalPath et AlternativePath depuis le fichier texte
    canonical_path_value = None
    alternative_path_value = None
    gene_canon = None
    gene_alt = None
    event_sexons_txt = None
    with open(ases_txt_path, 'r', encoding='utf-8') as file:
        print(ases_txt_path)
        for line in file:
            if line.startswith("CanonicalPath:"):
                canonical_path_value = line.split(":", 1)[1].strip()
            elif line.startswith("AlternativePath:"):
                alternative_path_value = line.split(":", 1)[1].strip()
            elif line.startswith("GeneCAN:") :
                print("Found GeneCAN line")
                gene_canon = line.split(":", 1)[1].strip()
            elif line.startswith("GeneALT:") :
                gene_alt = line.split(":", 1)[1].strip()
            elif line.startswith("PRESENCE :") or line.startswith("CAN :"):
                # S-exons de l'event, lus ici et non depuis ID_exon : c'est cette
                # ligne que la regle des flancs adjacents a ete validee a utiliser.
                event_sexons_txt = line.split(":", 1)[1].strip()
            if gene_canon and gene_alt :
                break
            if canonical_path_value and alternative_path_value:
                break
    if not canonical_path_value or not alternative_path_value:
        print("Les valeurs CanonicalPath ou AlternativePath n'ont pas été trouvées dans le fichier texte.")
    if not gene_canon or not gene_alt :
        print("Les valeurs GeneCAN ou GeneALT n'ont pas été trouvées dans le fichier texte.")
    
    # 2. Charger le CSV et filtrer la ligne correspondante
    df = pd.read_csv(ases_csv_path)
    # Pour diagnostic : afficher les colonnes disponibles
   
   
    # Only the ALT genes (those that skip the exon) should populate seed_ALT.
    # When the CSV row is found in the inverted orientation, thoraxe's CanonicalPathGenes
    # corresponds to our ALT and vice versa.
    filtered_df = df[(df["CanonicalPath"] == canonical_path_value) & (df["AlternativePath"] == alternative_path_value)]
    if filtered_df.empty:
        filtered_df = df[(df["CanonicalPath"] == alternative_path_value) & (df["AlternativePath"] == canonical_path_value)]
        if filtered_df.empty:
            print("Aucune ligne du CSV ne correspond aux valeurs extraites du fichier texte.")
            gene_ids = []
        else :
            alt_ids = filtered_df.iloc[0]["CanonicalPathGenes"]
            gene_ids = list(set(alt_ids.split("/") if isinstance(alt_ids, str) and alt_ids.strip() else []))

    else:
        alt_ids = filtered_df.iloc[0]["AlternativePathGenes"]
        gene_ids = list(set(alt_ids.split("/") if isinstance(alt_ids, str) and alt_ids.strip() else []))

    if not gene_ids:
        print("Aucun gene ID trouvé dans le CSV pour les conditions spécifiées.")
    
    # 4. Lire le MSA (FASTA) et conserver uniquement les enregistrements dont l'ID correspond à filtered_map
    records = list(SeqIO.parse(msa_deletion_path, "fasta"))
    def annotate_record(record, label):
        """Append ALT label to the FASTA description, avoiding duplicates."""
        parts = record.description.split(None, 1)
        rest = parts[1] if len(parts) > 1 else ""
        # Remove existing ALT markers if any
        rest = re.sub(r"ALT(?:_donor|_acceptor)?", "", rest).strip()
        new_rest = " ".join(filter(None, [rest, label]))
        record.description = f"{record.id} {new_rest}".strip()

    keep_exact = list(filtered_map.keys())
    keep_prefixes = {fid.split('.')[0] for fid in keep_exact}
    filtered_records = []
    for record in records:
        token = record.id
        base_token = token.split('.')[0]
        label = None
        if token in filtered_map:
            label = filtered_map[token]
        elif base_token in filtered_map:
            label = filtered_map[base_token]
        elif base_token in keep_prefixes:
            matched_key = next((key for key in keep_exact if key.split('.')[0] == base_token), None)
            if matched_key:
                label = filtered_map[matched_key]

        if label:
            record.seq = Seq('-' * len(record.seq))
            annotate_record(record, label)
            filtered_records.append(record)

    records = filtered_records

    # 5. Déterminer la longueur des séquences du MSA
    if records:
        seq_length = len(records[0].seq)
    else:
        seq_length = 100  # Valeur par défaut si le MSA est vide
    
    # 6. Pour chaque gene ID extrait, créer un enregistrement avec une séquence composée uniquement de gaps
    #Check if gene_canon and gene_alt are defined
    
    if gene_alt :
        gene_ids = list(set(gene_ids + gene_alt.split("/")))

    # 6bis. Option --absence_flancs_adjacents : DERIVER les genes d'absence du
    # path_table, au lieu de les lire dans la table d'ASE. Quand thoraxe n'a pas de
    # ligne d'event pour la cassette -- cas des micro-exons -- AlternativePathGenes
    # est vide, et c'est une absence d'information, pas un zero : le path_table,
    # lui, porte bien les transcrits qui sautent l'exon. La liste derivee REMPLACE
    # donc celle de thoraxe. Voir genes_absence_flancs_adjacents pour la validation.
    genes_ecartes = []
    if restrict_adjacent_flanks:
        cibles = [t for t in (event_sexons_txt or "").split("/") if t] or list(event_sexons or [])
        retenus, _, paires = genes_absence_flancs_adjacents(
            path_table_path, query_gene_id, cibles)
        if retenus is not None and not retenus:
            # Regle applicable mais aucun gene retenu : aucun chemin de l'ESG ne
            # saute l'exon avec ses deux flancs colles. On ne substitue pas un
            # ensemble vide a celui de thoraxe sur ce seul constat -- on garde ce
            # que thoraxe proposait, et on le trace.
            print("[absence-flancs] ATTENTION aucun gene ne satisfait la regle -> "
                  "liste ThorAxe gardee telle quelle (sinon event indatable)")
            with open(os.path.join(os.path.dirname(msa_deletion_path_output),
                                   "abs_exon_thoraxe_non_restreint.txt"), "w",
                      encoding="utf-8") as fh:
                fh.write("regle des flancs adjacents applicable mais sans gene retenu : "
                         f"aucun chemin n'enchaine les flancs de l'event sur {query_gene_id}.\n"
                         f"{len(gene_ids)} genes de ThorAxe conserves sans restriction.\n")
            retenus = None
        if retenus is None:
            # Pas de flanc des deux cotes sur la requete : la regle ne peut pas etre
            # evaluee, aucun gene ne peut la satisfaire. On NE vide PAS les absences
            # sur un doute -- on garde la liste de ThorAxe et on le trace, pour que
            # l'event soit identifiable au lieu de passer en silence.
            print("[absence-flancs] ATTENTION regle inapplicable (pas de flanc des deux "
                  "cotes sur la requete) -> liste ThorAxe gardee telle quelle")
            marqueur = os.path.join(os.path.dirname(msa_deletion_path_output),
                                    "abs_exon_thoraxe_non_restreint.txt")
            with open(marqueur, "w", encoding="utf-8") as fh:
                fh.write("regle des flancs adjacents inapplicable : aucun chemin de la "
                         f"requete {query_gene_id} n'encadre l'event des deux cotes.\n"
                         f"{len(gene_ids)} genes de ThorAxe conserves sans restriction.\n")
        else:
            # La regle REMPLACE la liste de ThorAxe, elle ne la filtre pas : quand
            # ThorAxe n'a pas de ligne d'event (micro-exons), cette liste est vide,
            # et une intersection effacerait tout. L'ensemble d'absences est derive
            # du path_table, ce qui est precisement le but de l'option.
            avant = set(gene_ids)
            gene_ids = sorted(retenus)
            genes_ecartes = sorted(avant - retenus)
            print("[absence-flancs] paires de flancs sur la requete : "
                  + ";".join(f"{a}>{b}" for a, b in sorted(paires)))
            print(f"[absence-flancs] ThorAxe proposait {len(avant)} genes ; la regle en "
                  f"retient {len(gene_ids)} ({len(genes_ecartes)} de ThorAxe ecartes, "
                  f"{len(retenus - avant)} ajoutes)")
            if genes_ecartes:
                trace = os.path.join(os.path.dirname(msa_deletion_path_output),
                                     "abs_exon_thoraxe_ecartes.txt")
                with open(trace, "w", encoding="utf-8") as fh:
                    fh.write("\n".join(genes_ecartes) + "\n")

    ecartes = set(gene_ids) & genes_portant_l_exon(path_table_path, alternative_path_value,
                                                   [x for x in (event_sexons_txt or "").split("/") if x])
    if ecartes:
        print(f"[absence] {len(ecartes)}/{len(gene_ids)} genes of the alternative path carry the exon: not absences")
        gene_ids = [g for g in gene_ids if g not in ecartes]

    for gene_id in gene_ids:
        gap_seq = "-" * seq_length
        gap_record = SeqRecord(Seq(gap_seq), id=gene_id, description="")
        records.append(gap_record)
    
    # 7. Réécrire le fichier MSA avec les enregistrements modifiés
    with open(msa_deletion_path_output, 'w', encoding='utf-8') as file:
        SeqIO.write(records, file, "fasta")
    
    print(f"MSA filtré et modifié sauvegardé sous {msa_deletion_path_output}")

   

def treat_a3m(a3m_path):
    '''
    Add a suffix .1, .2, .3, etc. to duplicate IDs in an A3M FASTA file.
    The ID is the string before the first whitespace. Duplicates get .1, .2, ... appended.
    The file is rewritten in place.
    '''
    seen = {}
    out_lines = []

    with open(a3m_path, 'r') as f:
        for line in f:
            if line.startswith('>'):
                header = line.rstrip('\n')
                # use regex to split ID (group 1) and rest (group 2)
                m = re.match(r'>(\S+)(.*)', header)
                if m:
                    base_id, rest = m.group(1), m.group(2)
                    count = seen.get(base_id, 0)
                    if count == 0:
                        new_id = base_id
                    else:
                        new_id = f"{base_id}.{count}"
                    seen[base_id] = count + 1
                    out_lines.append(f">{new_id}{rest}\n")
                else:
                    # fallback: keep as is
                    out_lines.append(line)
            else:
                out_lines.append(line)

    # overwrite file
    with open(a3m_path, 'w') as f:
        f.writelines(out_lines)


if __name__ == "__main__":

    #################################


    parser = argparse.ArgumentParser(
        description="Script Alignement_ESG"
          )
    parser.add_argument("gene_name", help="Nom du gène")
    parser.add_argument("transcrit_id", help="ID du transcrit à utiliser")
    parser.add_argument("a3m_path", help="Chemin vers le fichier a3m")
    parser.add_argument("gene_id_query", help="ID du gène pour la requête")
    parser.add_argument("output_dir", help="Répertoire de sortie")
    parser.add_argument("shire_dir", help="Répertoire de shire")
    parser.add_argument("--f", type=float, help="Seuil de filtrage pour les exons", default=None)
    parser.add_argument("--event_type",help="type of splicing event : cassette, mut_exclusive ", default = None)
    parser.add_argument("--filter_evalue", type=float, default=None, help="E-value threshold for HMM filtering of cassette MSA. None = disabled.")
    parser.add_argument("--filter_bit", type=float, default=None, help="Min bit-score to keep (optional, AND with filter_evalue).")
    parser.add_argument("--filter_bit_res", type=float, default=None, help="Min bit/residue to keep (optional, AND with filter_evalue).")
    parser.add_argument("--ali", action="store_true",
                        help="Réaligner le MSA concaténé pour minimiser les gaps.")
    parser.add_argument("--filtr", action="store_true",
                        help="Retirer les séquences avec plus de 90%% de gaps dans le MSA concaténé.")
    parser.add_argument("--filtr_gap_threshold", type=float, default=0.9,
                        help="Seuil (0-1) du pourcentage de gaps pour --filtr (défaut 0.9).")
    parser.add_argument("--extand",help="Extand the event region with neighbor exons", action="store_true")
    parser.add_argument("--all_path", action="store_true",
                        help="Align all s-exons along the canonical path (not just event + neighbors)")
    parser.add_argument("--all_path_and_filter", action="store_true",
                        help="Align all s-exons along the canonical path AND apply HMM filtering on each (implies --all_path)")
    parser.add_argument("--lvl_filter_del", type=int, choices=[0, 1, 2], default=2,
                        help="Niveau de filtrage des séquences ALT (deletion): 2=ALT_M_M uniquement, 1=exclure ALT_G_G, 0=tout garder (défaut: 2)")
    parser.add_argument("--absence_flancs_adjacents", action="store_true",
                        help="Restreint les genes d'absence de ThorAxe a ceux portant un chemin ou "
                             "le s-exon flanquant amont est immediatement suivi du flanquant aval "
                             "(flancs lus sur la requete). A utiliser quand ThorAxe n'a pas de ligne "
                             "d'event pour la cassette -- cas des micro-exons, dont le s-exon est "
                             "propre a la requete (identifiant 0_*) et n'est donc jamais appareille. "
                             "Sans cette option, la liste de ThorAxe est prise telle quelle.")

    args = parser.parse_args()

    gene_name = args.gene_name
    query_transcrit_id = args.transcrit_id
    a3m_fichier = args.a3m_path
    gene_id_query = args.gene_id_query
    output_base = args.output_dir
    shire_dir = args.shire_dir
    event_type = args.event_type
    realign_concat = True # to realign the SEED
    filter_concat = True # to filter the SEED
    filter_gap_threshold = 0.90 # filter sequences with more than 90% gaps in the SEED
    extand = args.extand # to extand the event region with neighbor exons
    if args.all_path_and_filter:
        all_protein_path = True
        filter_all = True
    elif args.all_path:
        all_protein_path = True
        filter_all = False
    else:
        all_protein_path = False
        filter_all = False
    GAP = 60 # gap threshold for filtering alignement 
    IDENTITY = 10e-2 # e_value threshold for filtering alignement


    cut_extand = 3 #cut at cut_extand for the extand can if extand = True
    min_residues_for_neighbor = 9 # min residues to consider a neighbor exon

    epsilon = 0 # parameter for move artficially the border of a exons for analyses 


    filter_evalue = args.filter_evalue
    filter_bit = args.filter_bit
    filter_bit_res = args.filter_bit_res

    PREFIXES_SEED = (
    "ENS", "Wb", "Wb", "Fb", "G0", "Mg", "Pa",
    "YD", "YE", "YG", "YJ", "YM"
)


    #################################
    GENE = output_base + "/" + gene_name + "/"
    SHIRE = GENE + shire_dir + "/"
    msa_directory = GENE + "thoraxe/msa/"
    path_table_path = GENE + "thoraxe/path_table.csv"
    dictFname = GENE + '/thoraxe/phylosofs/s_exons.tsv'

    if len(query_transcrit_id) > 100 : 
        query_transcrit_id_path = query_transcrit_id[:100]
    else :
        query_transcrit_id_path = query_transcrit_id

    nouveau_repertoire = SHIRE + "New_alignement/" + query_transcrit_id_path.replace('/', '_') + "/"
    s_exon_table_path = GENE + "thoraxe/s_exon_table.csv"
    ases_csv_path = GENE + "thoraxe/ases_table.csv"

    inter_path = SHIRE + "inter/"
    ases_txt = SHIRE + "/ases.txt"
    nouveau_repertoire_msa_red = SHIRE + "New_alignement/exclusif_paths/" 

    #################################

    catch_crashes(SHIRE, "align")
    path_type, exons_id_red = find_transcript_exons_and_type(ases_txt, query_transcrit_id)
    os.makedirs(nouveau_repertoire_msa_red, exist_ok=True)
    
    #treat_a3m(a3m_fichier)

    ID_exon, exon_coordinates_transcript,exons_id_red = process_transcript(gene_id_query, GAP, IDENTITY, inter_path, msa_directory,
                                                           path_table_path,
                                                    nouveau_repertoire, query_transcrit_id,s_exon_table_path,
                                                    a3m_fichier,exons_id_red,path_type,filter_all,nouveau_repertoire_msa_red,event_type,filter_evalue,epsilon,
                                                    extand, all_protein_path,cut_extand,min_residues_for_neighbor, filter_bit=filter_bit, filter_bit_res=filter_bit_res)

    # Check if any canonical s_exons had no sequences in the MSA
    output_txt = os.path.join(nouveau_repertoire, "output.txt")
    if os.path.isfile(output_txt):
        for line in open(output_txt, encoding="utf-8", errors="ignore"):
            if line.startswith("Canonique s-exons empty"):
                import ast as _ast
                empty_sexons = _ast.literal_eval(line.split(":", 1)[1].strip())
                if empty_sexons:
                    error_path = os.path.join(SHIRE, "error.txt")
                    with open(error_path, "w") as _f:
                        _f.write(f"Input MSA does not contain event of interest (empty s-exons: {empty_sexons})\n")
                    write_failure(SHIRE, "align", "EMPTY_SEXON", f"no sequence for s-exons {empty_sexons}")
                    print(f"[ERROR] Canonical s-exons with no MSA sequences: {empty_sexons} — stopping.")
                    sys.exit(1)

    output_fasta = create_concatenated_fasta(nouveau_repertoire, path_type, exons_id_red, nouveau_repertoire_msa_red)
    print("creation table presence exons")
    long_protein = longprotein(nouveau_repertoire, 10e-2)
    
  

    if event_type == "cassette":
        print("analyse for cassette event")
        #neighbor_groups = compute_group_neighbors(ID_exon[0], exons_id_red, exon_coordinates_transcript, cut_extand)
        #print("ID_exon[0]:", ID_exon[0])
        #print("exon_id_red: ",exons_id_red)
        #print("Neighbor groups:", neighbor_groups)
       
        all_labels, filtered_labels = filter_deletion(long_protein, lvl=args.lvl_filter_del)

        msa_deletion_raw = os.path.join(nouveau_repertoire, "msa_s_exon_deletion_raw.fasta")
        msa_deletion = os.path.join(nouveau_repertoire,"msa_s_exon_deletion.fasta")
        # Toute séquence du set alt absente de la table d'états n'a été retrouvée dans
        # aucun s-exon flanquant → donneur ET accepteur absents → ALT_G_G dès la source,
        # pour qu'elle soit étiquetée partout (pas seulement à l'annotation). N'affecte
        # PAS filtered_labels (déjà calculé ci-dessus, M_M only) → datation inchangée.
        if os.path.isfile(msa_deletion_raw):
            for _rec in SeqIO.parse(msa_deletion_raw, "fasta"):
                all_labels.setdefault(_rec.id, "ALT_G_G")
        print(len(all_labels), "IDs total,", len(filtered_labels), "retained after filtering (lvl={}).".format(args.lvl_filter_del))
        annotate_raw_deletion_msa(all_labels, msa_deletion_raw, os.path.join(nouveau_repertoire_msa_red, "alt_no_filtered.fasta"))
        modifiy_deletion_msa(filtered_labels, msa_deletion_raw, ases_csv_path, ases_txt, msa_deletion,
                             path_table_path=path_table_path,
                             query_gene_id=gene_id_query,
                             event_sexons=ID_exon,
                             restrict_adjacent_flanks=args.absence_flancs_adjacents)
        # Create a can_ali.fasta,alt_ali.fasta,seed_CAN.fasta,seed_ALT.fasta
        can_ali = list(SeqIO.parse(os.path.join(nouveau_repertoire,"msa_s_exon_EVENT.fasta"), "fasta"))
        alt_ali = list(SeqIO.parse(msa_deletion, "fasta"))
        seed_CAN = list(SeqIO.parse(os.path.join(nouveau_repertoire,"concatenated_event.fasta"), "fasta"))
        #seed_ALT is the alt_ali with only the ID that begin by ENS or Wb :
        seed_ALT = []
        for record in alt_ali:
            if record.id.startswith(PREFIXES_SEED):
                seed_ALT.append(record)
        seed_ALT = MultipleSeqAlignment(seed_ALT)
        can_no_filtered = list(SeqIO.parse(os.path.join(nouveau_repertoire,"msa_s_exon_cassette_no_filtered.fasta"), "fasta"))
        non_taken = list(SeqIO.parse(os.path.join(nouveau_repertoire,"msa_s_exon_NON_TAKEN.fasta"), "fasta"))
        SeqIO.write(can_ali,os.path.join(nouveau_repertoire_msa_red,"can_ali.fasta"), "fasta")
        SeqIO.write(alt_ali,os.path.join(nouveau_repertoire_msa_red,"alt_ali.fasta"), "fasta")
        SeqIO.write(seed_CAN,os.path.join(nouveau_repertoire_msa_red,"seed_CAN.fasta"), "fasta")
        SeqIO.write(seed_ALT,os.path.join(nouveau_repertoire_msa_red,"seed_ALT.fasta"), "fasta")
        SeqIO.write(can_no_filtered,os.path.join(nouveau_repertoire_msa_red,"can_no_filtered.fasta"), "fasta")
        SeqIO.write(non_taken,os.path.join(nouveau_repertoire_msa_red,"non_taken.fasta"), "fasta")
        plot_msa_logo_with_gaps(os.path.join(nouveau_repertoire_msa_red,"can_ali.fasta"),os.path.join(nouveau_repertoire_msa_red,"cassette_full.png"))
        plot_msa_logo_with_gaps(os.path.join(nouveau_repertoire_msa_red,"seed_CAN.fasta"),os.path.join(nouveau_repertoire_msa_red,"cassette_seed.png"))
