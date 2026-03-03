"""PYTHON SCRIPT TO PRODUCE AN ALIGNMENT PLOT."""

import argparse
import os
import sys
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd  # retained for backwards compatibility
from Bio import SeqIO
from Bio.Seq import Seq

alph = ["a","c","d","e","f","g","h","i","k","l","m","n","p","q","r","s","t","v","w","y","-",'x', 'b', 'z', 'u', 'j']
alph = [i.upper() for i in alph]
d_aa_id = dict(zip(alph, range(1, len(alph) + 1)))


def toNum(msa, d_aa_id):
    Ls = len(msa[0])
    N = len(msa)
    msaNum = np.array([[d_aa_id[x] for x in seq if x in alph] for seq in msa])
    return msaNum


def plot_msa_v2(MSA_file_path, d_aa_id, path, plotTitle, sort_lines=True, dpi=100):
    pp_MSA = [str(x.seq) for x in list(SeqIO.parse(MSA_file_path, "fasta"))]
    if not pp_MSA:
        raise ValueError(f"No sequences found in {MSA_file_path}")

    seqQuery = pp_MSA[0]
    seqQueryNum = [d_aa_id[x] for x in seqQuery if x in d_aa_id]
    Ls = [len(seqQuery)]
    Ln = np.cumsum([0] + Ls)
    msaNum = toNum(pp_MSA, d_aa_id)
    gap = msaNum != 21
    qid = msaNum == seqQueryNum

    gapid = np.stack([gap[:, Ln[i]:Ln[i + 1]].max(-1) for i in range(len(Ls))], -1)
    lines = []
    Nn = []

    for g in np.unique(gapid, axis=0):
        i = np.where((gapid == g).all(axis=-1))
        qid_ = qid[i]
        gap_ = gap[i]
        seqid = np.stack([qid_[:, Ln[i]:Ln[i + 1]].mean(-1) for i in range(len(Ls))], -1).sum(-1) / (g.sum(-1) + 1e-8)
        non_gaps = gap_.astype(float)
        non_gaps[non_gaps == 0] = np.nan
        if sort_lines:
            lines_ = non_gaps[seqid.argsort()] * seqid[seqid.argsort(), None]
        else:
            lines_ = non_gaps[::-1] * seqid[::-1, None]
        Nn.append(len(lines_))
        lines.append(lines_)

    Nn = np.cumsum(np.append(0, Nn))
    lines = np.concatenate(lines, 0)

    plt.figure(figsize=(15, 9), dpi=dpi)
    plt.imshow(
        lines,
        interpolation='nearest',
        aspect='auto',
        cmap="rainbow_r",
        vmin=0,
        vmax=1,
        origin='lower',
        extent=(0, lines.shape[1], 0, lines.shape[0])
    )
    for i in Ln[1:-1]:
        plt.plot([i, i], [0, lines.shape[0]], color="black")
    for j in Nn[1:-1]:
        plt.plot([0, lines.shape[1]], [j, j], color="black")

    plt.plot((np.isnan(lines) == False).sum(0), color='black')
    plt.rcParams['savefig.facecolor'] = 'white'
    plt.xlim(0, lines.shape[1])
    plt.ylim(0, lines.shape[0])
    cbar = plt.colorbar(label="Sequence identity to query")
    cbar.set_label("Sequence identity to query", size=24)
    cbar.ax.tick_params(labelsize=20)
    plt.xlabel("Positions", fontsize=28)
    plt.ylabel("Sequences", fontsize=28)
    plt.tick_params(axis='y', labelsize=28)
    plt.tick_params(axis='x', labelsize=28)
    plt.savefig(path, dpi=300, format='jpg')
    plt.close()


def remove_lowercase(records):
    """Return new SeqRecord list with lowercase characters removed."""
    cleaned = []
    for record in records:
        new_record = record[:]
        seq = ''.join(ch for ch in str(record.seq) if not ch.islower())
        new_record.seq = Seq(seq)
        cleaned.append(new_record)
    return cleaned


def main():
    parser = argparse.ArgumentParser(
        description="Produce an alignment plot; optionally strip lowercase insertions."
    )
    parser.add_argument("msa", help="Path to the input MSA file.")
    parser.add_argument(
        "--strip-lowercase",
        action="store_true",
        help="Remove lowercase characters from all sequences before plotting.",
    )
    parser.add_argument(
        "--clean-output",
        type=Path,
        help="Path to write the cleaned MSA when --strip-lowercase is used (default: temp file).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Destination for the plot image (default: <msa>.jpg).",
    )
    parser.add_argument("--dpi", type=int, default=150, help="Plot DPI (default 150).")
    args = parser.parse_args()

    msa_path = Path(args.msa)
    if not msa_path.exists():
        print(f"MSA file not found: {msa_path}", file=sys.stderr)
        sys.exit(1)

    records = list(SeqIO.parse(msa_path, "fasta"))
    if not records:
        print(f"No sequences found in {msa_path}", file=sys.stderr)
        sys.exit(1)

    tmp_file = None
    plot_source = msa_path

    if args.strip_lowercase:
        cleaned_records = remove_lowercase(records)
        if args.clean_output:
            SeqIO.write(cleaned_records, args.clean_output, "fasta")
            plot_source = Path(args.clean_output)
        else:
            tmp_file = tempfile.NamedTemporaryFile(
                mode="w", suffix=msa_path.suffix or ".fasta", delete=False
            )
            SeqIO.write(cleaned_records, tmp_file.name, "fasta")
            tmp_file.close()
            plot_source = Path(tmp_file.name)

    plot_title = plot_source.name
    output_path = args.output or plot_source.with_suffix(plot_source.suffix + ".jpg")
    plot_msa_v2(str(plot_source), d_aa_id, str(output_path), plot_title, sort_lines=True, dpi=args.dpi)

    if tmp_file is not None:
        try:
            os.remove(tmp_file.name)
        except OSError:
            pass


if __name__ == "__main__":
    main()
