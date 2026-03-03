import os
import pandas as pd
from Bio import SeqIO
import argparse
import matplotlib.pyplot as plt
from ete3 import Tree


def count_sequences(file_path):
    """Count the number of sequences in a FASTA file."""
    if os.path.exists(file_path):
        return sum(1 for _ in SeqIO.parse(file_path, "fasta"))
    return 0


def extract_consensus_sequence(hmm_file):
    """Extract the consensus sequence from an HMM file."""
    if not os.path.exists(hmm_file):
        return None
    with open(hmm_file, 'r') as file:
        in_sequence_block = False
        for line in file:
            line = line.strip()
            if line.startswith(">Consensus"):
                in_sequence_block = True
                continue
            if in_sequence_block and line:
                return line
    return None


def kl_info(kl_path):
    """Extract KL information from a file."""
    if not os.path.exists(kl_path):
        return None, None
    mean_kl = None
    count_above_5 = None
    with open(kl_path, 'r') as file:
        for line in file:
            if "Mean of mean_kl" in line:
                mean_kl = float(line.split(":")[1].strip())
            elif "Number of mean_kl > 5" in line:
                count_above_5 = int(line.split(":")[1].strip())
    return mean_kl, count_above_5


def parse_date_info(date_file, column_mapping):
    """Parse the date.txt file to extract key information."""
    if not os.path.exists(date_file):
        return {column: None for column in column_mapping.values()}
    data = {column: None for column in column_mapping.values()}
    with open(date_file, 'r') as file:
        for line in file:
            line = line.strip()
            if "Root clade" in line:
                data[column_mapping["root_clade"]] = line.split(":")[1].strip()
            elif "Root age" in line:
                data[column_mapping["root_age"]] = line.split(":")[1].strip().replace("MYA", "").strip()
            elif "Ancestral" in line:
                data[column_mapping["ancestral_state"]] = line.split(":")[1].strip()
            elif "Clade Emergence" in line:
                data[column_mapping["emergence_clade"]] = line.split(":")[1].strip()
            elif "Date Emergence" in line:
                data[column_mapping["emergence_age"]] = line.split(":")[1].strip().replace("MYA", "").strip()
    return data


def count_species_types(filtered_tsv_path):
    """
    Count the number of ALT, CAN, and BOTH species in a TSV file
    en ne regardant que les deux premières colonnes (Species, Presence).
    """
    counts = {"ALT": 0, "CAN": 0, "BOTH": 0, "TOTAL": 0}
    if not os.path.exists(filtered_tsv_path):
        return counts

    with open(filtered_tsv_path, 'r', encoding='utf-8') as f:
        # sauter l’en-tête
        header = next(f, None)
        for line in f:
            line = line.strip()
            if not line:
                continue
            # ne splittez qu'aux deux premiers onglets
            parts = line.split('\t', 2)
            # si on n'a pas au moins deux colonnes, on ignore
            if len(parts) < 2:
                continue
            presence = parts[1]
            if presence in counts:
                counts[presence] += 1

    counts["TOTAL"] = counts["ALT"] + counts["CAN"] + counts["BOTH"]
    return counts


def generate_gene_csv(gene_name, base_path_prim, output_csv, column_mapping, kl_columns, hmm_files, date_columns_a3m, date_columns_thoraxe):
    """Generate a CSV file with sequence counts, KL information, date info, species counts, and HMM sequences."""
    base_path = os.path.join(base_path_prim, "New_alignement/exclusif_paths")
    fasta_paths = {file: os.path.join(base_path, file) for file in column_mapping.keys()}
    kl_path = os.path.join(base_path, "info_kl_position.txt")
    hmm_paths = {file: os.path.join(base_path, file) for file in hmm_files.keys()}
    date_a3m_path = os.path.join(base_path_prim, "date_a3m", "date.txt")
    date_thoraxe_path = os.path.join(base_path_prim, "date_thoraxe", "date.txt")
    filtered_a3m_path = os.path.join(base_path_prim, "date_a3m", "filtered.tsv")
    filtered_thoraxe_path = os.path.join(base_path_prim, "date_thoraxe", "filtered.tsv")

    # Get sequence counts
    sequence_counts = {
        column_mapping[file]: count_sequences(path) for file, path in fasta_paths.items()
    }

    # Get KL information
    mean_kl, count_above_5 = kl_info(kl_path)
    kl_info_data = {kl_columns["mean_kl"]: mean_kl, kl_columns["count_above_5"]: count_above_5}

    # Get HMM sequences
    hmm_sequences = {
        hmm_files[file]: extract_consensus_sequence(path) for file, path in hmm_paths.items()
    }

    # Get date information
    date_a3m_info = parse_date_info(date_a3m_path, date_columns_a3m)
    date_thoraxe_info = parse_date_info(date_thoraxe_path, date_columns_thoraxe)

    # Get species counts
    species_counts_a3m = count_species_types(filtered_a3m_path)
    species_counts_thoraxe = count_species_types(filtered_thoraxe_path)

    # Combine all data into a single dictionary
    data = {
        "gene": gene_name,
        **sequence_counts,
        **kl_info_data,
        **hmm_sequences,
        **date_a3m_info,
        **date_thoraxe_info,
        "Ensembl + Uniprot/Env ALT Species Count": species_counts_a3m["ALT"],
        "Ensembl + Uniprot/Env CAN Species Count": species_counts_a3m["CAN"],
        "Ensembl + Uniprot/Env BOTH Species Count": species_counts_a3m["BOTH"],
        "Ensembl + Uniprot/Env Total Species Count": species_counts_a3m["TOTAL"],
        "Ensembl ALT Species Count": species_counts_thoraxe["ALT"],
        "Ensembl CAN Species Count": species_counts_thoraxe["CAN"],
        "Ensembl BOTH Species Count": species_counts_thoraxe["BOTH"],
        "Ensembl Total Species Count": species_counts_thoraxe["TOTAL"],
    }

    df = pd.DataFrame([data])


    df.to_csv(output_csv, index=False)
    print(f"CSV generated at {output_csv}")



if __name__ == "__main__":
    # Définir les arguments de ligne de commande
    parser = argparse.ArgumentParser(description="Generate CSV with sequence and alignment data for a given gene.")
    parser.add_argument("--gene", type=str, required=True, help="Gene name to process.")
    parser.add_argument("--base_path", type=str, required=True, help="Base path where gene directories are located.")
    parser.add_argument("--shire_dir", type=str, help="Base directory for output files.")

    args = parser.parse_args()

    # Récupérer les arguments
    gene = args.gene
    base_path_prim = args.base_path + "/" + gene + "/" + args.shire_dir + "/"
    output_csv = base_path_prim + "/infos.csv"
    date_a3m = os.path.join(base_path_prim, "date_a3m")
    date_thoraxe = os.path.join(base_path_prim, "date_thoraxe")
    tree_a3m = os.path.join(date_a3m, "final_tree_pastml", "named.tree_final_tree.nwk")
    tree_thoraxe = os.path.join(date_thoraxe, "final_tree_pastml", "named.tree_final_tree.nwk")
 

    # Configuration des colonnes et fichiers
    column_mapping = {
        "alt_ali.fasta": "Number of alternative sequences (Ensembl + Uniprot/Env)",
        "can_ali.fasta": "Number of canonical sequences (Ensembl + Uniprot/Env)",
        "alt_no_filtered.fasta": "Number of alternative sequences with no filter (Ensembl + Uniprot/Env)",
        "can_no_filtered.fasta": "Number of canonical sequences with no filter (Ensembl + Uniprot/Env)",
        "seed_ALT.fasta": "Number of alternative sequences (Ensembl)",
        "seed_CAN.fasta": "Number of canonical sequences (Ensembl)",
    }

    kl_columns = {
        "mean_kl": "Mean KL",
        "count_above_5": "KL > 5 Count",
    }

    date_columns_a3m = {
        "root_clade": "Date Ensembl + Uniprot/Env Root Clade",
        "root_age": "Date Ensembl + Uniprot/Env Root Age",
        "ancestral_state": "Date Ensembl + Uniprot/Env Ancestral State",
        "emergence_clade": "Date Ensembl + Uniprot/Env Emergence Clade",
        "emergence_age": "Date Ensembl + Uniprot/Env Emergence Age",
    }

    date_columns_thoraxe = {
        "root_clade": "Date Ensembl Root Clade",
        "root_age": "Date Ensembl Root Age",
        "ancestral_state": "Date Ensembl Ancestral State",
        "emergence_clade": "Date Ensembl Emergence Clade",
        "emergence_age": "Date Ensembl Emergence Age",
    }

    hmm_files = {
        "can_ali.hmm": "CAN Ensembl + Uniprot/Env HMM profil",
        "alt_ali.hmm": "ALT Ensembl + Uniprot/Env HMM profil",
        "can_event.hmm": "CAN Ensembl HMM profil",
        "alt_event.hmm": "ALT Ensembl HMM profil",
    }

    # Appeler la fonction pour générer le CSV
    generate_gene_csv(gene, base_path_prim, output_csv, column_mapping, kl_columns, hmm_files, date_columns_a3m, date_columns_thoraxe)

    