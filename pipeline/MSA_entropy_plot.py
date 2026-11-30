import numpy as np
from Bio import AlignIO
import matplotlib.pyplot as plt
import sys
import logomaker as lm
import pandas as pd
import Redistribution as ali
from Bio.Align import MultipleSeqAlignment
import os
import subprocess
from io import StringIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import AlignIO



def calculate_gap_proportion(sequences):
    """
    Calcule la proportion de gaps pour chaque colonne dans l'alignement.
    """
    gap_proportion = []
    num_sequences = len(sequences)
    
    for i in range(len(sequences[0])):
        col = [seq[i] for seq in sequences]
        gap_count = col.count('-')
        gap_proportion.append(gap_count / num_sequences)
    
    return np.array(gap_proportion)

def create_msa_logo_colored(alignment, color_dict):
    seqs = [str(r.seq) for r in alignment]
    if not seqs:
        return None

    num_columns = len(seqs[0])
    counts = {pos: {} for pos in range(num_columns)}

    for pos in range(num_columns):
        # <-- on garde les tirets ----------------------------▼
        col = [seq[pos] for seq in seqs]
        total = len(col)
        for letter in col:
            counts[pos][letter] = counts[pos].get(letter, 0) + 1
        for letter in counts[pos]:
            counts[pos][letter] /= total

    return (pd.DataFrame.from_dict(counts, orient="index")
            .fillna(0))



def plot_aa_distributions(msa_path, position):
    msa = list(AlignIO.read(msa_path, "fasta"))
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY-'
    aa_counts = {aa: 0 for aa in amino_acids}
    for record in msa:
        aa = record.seq[position]
        if aa in amino_acids:
            aa_counts[aa] += 1

    # Normalize the counts to get the probability distribution
    total = sum(aa_counts.values())
    aa_probs = {aa: count / total for aa, count in aa_counts.items()}

    # Plotting
    plt.bar(aa_probs.keys(), aa_probs.values())
    plt.title(f'Amino Acid Distribution at Position {position }')
    plt.xlabel('Amino Acid')
    plt.ylabel('Frequency')
    plt.show()


def plot_kl_distribution(msa1_path, msa2_path):
    """Charge les MSA, calcule la KL divergence pour chaque position, et affiche un histogramme."""
    msa1 = list(AlignIO.read(msa1_path, "fasta"))
    msa2 = list(AlignIO.read(msa2_path, "fasta"))
    
    kl_divergences = []
    
    # Assurez-vous que les deux MSA ont la même longueur
    if len(msa1[0].seq) != len(msa2[0].seq):
        raise ValueError("Les deux MSA doivent avoir la même longueur")
    
    # Calculer la divergence KL pour chaque position
    for i in range(len(msa1[0].seq)):
        col1 = [record.seq[i] for record in msa1 if record.seq[i] in 'ACDEFGHIKLMNPQRSTVWY-']
        col2 = [record.seq[i] for record in msa2 if record.seq[i] in 'ACDEFGHIKLMNPQRSTVWY-']
        
        dist1 = ali.calculate_aa_distribution(col1)
        dist2 = ali.calculate_aa_distribution(col2)
    
        
        kl1 = ali.calculate_kl_divergence(dist1, dist2)
        kl2 = ali.calculate_kl_divergence(dist2, dist1)
        
        kl_divergences.append((kl1 + kl2) / 2)  # Prenez la moyenne symétrique
        
    # Afficher l'histogramme
    plt.figure(figsize=(10, 6))
    plt.hist(kl_divergences, bins=30, color='blue', alpha=0.7)
    plt.title('Distribution de la divergence KL entre deux MSA')
    plt.xlabel('Divergence KL')
    plt.ylabel('Nombre de positions')
def plot_combined_msa_analysis(msa1_path, msa2_path, output_dir, plot_name):
    """Logo ALT, logo CAN et, si possible, histogramme KL."""
    # ---------- Chargement sûr des MSA ----------
    msa1 = list(AlignIO.read(msa1_path, "fasta"))
    msa2 = list(AlignIO.read(msa2_path, "fasta"))
    if not msa1 or not msa2:
        raise ValueError("Un des deux MSA est vide.")

    # ---------- Palette AA + gap ----------
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY-'
    cmap        = plt.cm.get_cmap('tab20', len(amino_acids) - 1)
    colors      = {aa: cmap(i) for i, aa in enumerate(amino_acids[:-1])}
    colors['-'] = (0, 0, 0, 1)                       # tiret en noir plein

    # ---------- Filtrage colonnes full-gap (optionnel mais sûr) ----------
    if len(msa1[0].seq) == len(msa2[0].seq):
        keep = [i for i in range(len(msa1[0].seq))
                if not all(r.seq[i] == '-' for r in msa1+msa2)]
        msa1 = [SeqRecord(Seq(''.join(r.seq[i] for i in keep)),
                          id=r.id, description=r.description) for r in msa1]
        msa2 = [SeqRecord(Seq(''.join(r.seq[i] for i in keep)),
                          id=r.id, description=r.description) for r in msa2]

    # ---------- Logos ----------
    df1 = create_msa_logo_colored(msa1, colors)
    df2 = create_msa_logo_colored(msa2, colors)

    same_len = len(msa1[0].seq) == len(msa2[0].seq)
    n_rows   = 3 if same_len else 2        # KL uniquement si longueurs égales

    fig = plt.figure(figsize=(14, 2.2 * n_rows))
    gs  = fig.add_gridspec(n_rows, 1, hspace=0.4)

    ax_logo1 = fig.add_subplot(gs[0])
    ax_logo2 = fig.add_subplot(gs[1])

    ax_logo1.set_title("ALT", fontsize=14, pad=6)
    ax_logo2.set_title("CAN", fontsize=14, pad=6)

    if df1 is not None:
        lm.Logo(df1, ax=ax_logo1, color_scheme=colors)
    if df2 is not None:
        lm.Logo(df2, ax=ax_logo2, color_scheme=colors)

    # ---------- KL uniquement si longueurs compatibles ----------
    if same_len:
        ax_kl = fig.add_subplot(gs[2])

        kl_vals = []
        for i in range(len(msa1[0].seq)):
            col1 = [rec.seq[i] for rec in msa1]
            col2 = [rec.seq[i] for rec in msa2]

            d1 = ali.calculate_aa_distribution(col1)
            d2 = ali.calculate_aa_distribution(col2)

            k1 = ali.calculate_kl_divergence(d1, d2)
            k2 = ali.calculate_kl_divergence(d2, d1)
            kl_vals.append((k1 + k2) / 2)
        positions = np.arange(len(kl_vals))
        bar_width = 1.0

        ax_kl.bar(positions, kl_vals, width=bar_width, align='center', color='blue', edgecolor='black')
        ax_kl.set_xlim(-0.5, len(kl_vals) - 0.5)  # Aligne les bords comme dans les logos
        ax_kl.set_xticks(np.arange(0, len(kl_vals), 5))  # ticks réguliers, optionnel


        ax_kl.set_ylabel("KL divergence (bits)")
        ax_kl.set_title("Histogramme KL ALT vs CAN")

    else:
        print("MSA de longueurs différentes : KL sautée, logos seuls tracés.")

    # ---------- Export ----------
    out = os.path.join(output_dir, plot_name)
    plt.savefig(out, dpi=300, bbox_inches="tight")
    print(f"Figure enregistrée : {out}")
    plt.close()

# --------------------------------------------------------------------------- #
# Per-side logos, distribution matrices, KL vector, and combined plots.
# Used for both MSA_output/seed/ and MSA_output/expanded/.
# The KL bars (blue) are mutually-exclusive only; skipped/cassette has no KL.
# --------------------------------------------------------------------------- #
AA_GAP = 'ACDEFGHIKLMNPQRSTVWY-'


def _load_msa(path):
    """Return the list of records, or None if the file is missing/empty."""
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    try:
        recs = list(AlignIO.read(path, "fasta"))
    except Exception as exc:
        print(f"[WARN] cannot read {path}: {exc}")
        return None
    return recs or None


def _logo_colors():
    cmap = plt.cm.get_cmap('tab20', len(AA_GAP) - 1)
    colors = {aa: cmap(i) for i, aa in enumerate(AA_GAP[:-1])}
    colors['-'] = (0, 0, 0, 1)
    return colors


def save_single_logo(records, out_png, title):
    """Sequence logo of a single MSA (no KL bars)."""
    colors = _logo_colors()
    df = create_msa_logo_colored(records, colors)
    if df is None or df.empty:
        return
    fig, ax = plt.subplots(1, 1, figsize=(12, 2.2))
    lm.Logo(df, ax=ax, color_scheme=colors)
    ax.set_title(title, fontsize=14)
    ax.set_ylabel("Frequency")
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close()
    print(f"[logo] {out_png}")


def save_distribution_csv(records, out_csv):
    """Amino-acid frequency-per-position matrix (the logo data) to CSV."""
    df = create_msa_logo_colored(records, _logo_colors())
    if df is None:
        return
    df = df.reindex(columns=list(AA_GAP), fill_value=0.0)
    df.index = [i + 1 for i in df.index]
    df.index.name = "position"
    df.to_csv(out_csv)
    print(f"[csv]  {out_csv}")


def kl_vector(alt_records, can_records):
    """Symmetric per-position KL between ALT and CAN. None if lengths differ."""
    if len(alt_records[0].seq) != len(can_records[0].seq):
        return None
    kl = []
    for i in range(len(alt_records[0].seq)):
        c1 = [r.seq[i] for r in alt_records]
        c2 = [r.seq[i] for r in can_records]
        d1 = ali.calculate_aa_distribution(c1)
        d2 = ali.calculate_aa_distribution(c2)
        kl.append((ali.calculate_kl_divergence(d1, d2) +
                   ali.calculate_kl_divergence(d2, d1)) / 2)
    return np.array(kl)


def combined_logos_plot(alt_records, can_records, kl_vals, out_png):
    """ALT logo + CAN logo, plus blue KL bars when kl_vals is provided."""
    colors = _logo_colors()
    df_alt = create_msa_logo_colored(alt_records, colors)
    df_can = create_msa_logo_colored(can_records, colors)
    n_rows = 3 if kl_vals is not None else 2
    fig = plt.figure(figsize=(14, 2.2 * n_rows))
    gs = fig.add_gridspec(n_rows, 1, hspace=0.4)
    ax_alt = fig.add_subplot(gs[0])
    ax_can = fig.add_subplot(gs[1])
    ax_alt.set_title("ALT", fontsize=14, pad=6)
    ax_can.set_title("CAN", fontsize=14, pad=6)
    if df_alt is not None:
        lm.Logo(df_alt, ax=ax_alt, color_scheme=colors)
    if df_can is not None:
        lm.Logo(df_can, ax=ax_can, color_scheme=colors)
    if kl_vals is not None:
        ax_kl = fig.add_subplot(gs[2])
        pos = np.arange(len(kl_vals))
        ax_kl.bar(pos, kl_vals, width=1.0, align='center', color='blue', edgecolor='black')
        ax_kl.set_xlim(-0.5, len(kl_vals) - 0.5)
        ax_kl.set_ylabel("KL divergence (bits)")
        ax_kl.set_title("KL divergence ALT vs CAN (seed)")
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"[plot] {out_png}")


def generate_all_logos(directory, is_mex):
    """
    Produce, in `directory` (English file names):
      seed:     CAN_seed_logo.png, ALT_seed_logo.png,
                CAN_seed_distribution.csv, ALT_seed_distribution.csv,
                seed_KL.csv (MEX only), Combined_plot_of_seed_thoraxe.png
      expanded: CAN_expanded_logo.png, ALT_expanded_logo.png,
                expanded_combined.png (reuses the SEED KL, never recomputed)
    """
    seed_can = _load_msa(os.path.join(directory, "seed_CAN.fasta"))
    seed_alt = _load_msa(os.path.join(directory, "seed_ALT.fasta"))
    exp_can = _load_msa(os.path.join(directory, "can_ali.fasta"))
    exp_alt = _load_msa(os.path.join(directory, "alt_ali.fasta"))

    j = lambda f: os.path.join(directory, f)

    # ---- SEED: separate logos + distribution matrices ----
    if seed_can is not None:
        save_single_logo(seed_can, j("CAN_seed_logo.png"), "CAN (seed)")
        save_distribution_csv(seed_can, j("CAN_seed_distribution.csv"))
    if seed_alt is not None:
        save_single_logo(seed_alt, j("ALT_seed_logo.png"), "ALT (seed)")
        save_distribution_csv(seed_alt, j("ALT_seed_distribution.csv"))

    # ---- SEED KL (mutually-exclusive only) ----
    seed_kl = None
    if is_mex and seed_can is not None and seed_alt is not None:
        seed_kl = kl_vector(seed_alt, seed_can)
        if seed_kl is not None:
            pd.DataFrame({"position": np.arange(1, len(seed_kl) + 1),
                          "kl": seed_kl}).to_csv(j("seed_KL.csv"), index=False)
            print(f"[csv]  {j('seed_KL.csv')}")
    if seed_alt is not None and seed_can is not None:
        combined_logos_plot(seed_alt, seed_can, seed_kl,
                            j("Combined_plot_of_seed_thoraxe.png"))

    # ---- EXPANDED: separate logos + combined plot reusing the SEED KL ----
    if exp_can is not None:
        save_single_logo(exp_can, j("CAN_expanded_logo.png"), "CAN (expanded)")
    if exp_alt is not None:
        save_single_logo(exp_alt, j("ALT_expanded_logo.png"), "ALT (expanded)")
    if exp_alt is not None and exp_can is not None:
        exp_kl = seed_kl if (seed_kl is not None and
                             len(seed_kl) == len(exp_can[0].seq)) else None
        combined_logos_plot(exp_alt, exp_can, exp_kl, j("expanded_combined.png"))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python MSA_entropy_plot.py path_to_directory [mode: c|m]")
        sys.exit(0)
    directory = sys.argv[1]
    # mode 'm' (mutually-exclusive) -> KL bars ; 'c' (skipped/cassette) -> no KL.
    mode = sys.argv[2] if len(sys.argv) > 2 else None
    is_mex = (mode == "m")

    if not os.path.exists(os.path.join(directory, "can_ali.fasta")):
        print(f"Error: {os.path.join(directory, 'can_ali.fasta')} not found.")
        sys.exit(1)

    generate_all_logos(directory, is_mex)