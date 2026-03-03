"""Generate a coverage plot for an A3M alignment and enrich headers with identity."""

import numpy as np
import os
import re
import matplotlib.pyplot as plt
import sys
from pathlib import Path

alph = ["a","c","d","e","f","g","h","i","k","l","m","n","p","q","r","s","t","v","w","y","-",'x', 'b', 'z', 'u', 'j']
alph = [i.upper() for i in alph]
d_aa_id = dict(zip(alph, range(1,len(alph)+1)))
ALPHABET_SET = set(d_aa_id.keys())
IDENTITY_TAG = "Identity_tot_prot="
IDENTITY_RE = re.compile(rf"(?:^|\s){IDENTITY_TAG}[^\s]+")


def toNum(msa, d_aa_id):
    """Convert cleaned alignment strings to numeric representation."""
    numeric = []
    for seq in msa:
        clean = _clean_alignment(seq)
        numeric.append([d_aa_id[x] for x in clean if x in d_aa_id])
    return np.array(numeric)


def _clean_alignment(seq: str) -> str:
    """
    Uppercase amino-acid letters, drop lowercase insertions,
    and keep recognised gap symbols.
    """
    clean = []
    for ch in seq:
        if ch == "-":
            clean.append("-")
            continue
        if ch.islower():
            # A3M lowercase letters are insertions; skip them to keep
            # all sequences aligned on the query coordinates.
            continue
        up = ch.upper()
        if up in ALPHABET_SET:
            clean.append(up)
    return "".join(clean)


def _compute_identity(query: str, target: str) -> float:
    """Identity penalising deletions (target gaps when query has residues)."""
    if not query or not target:
        return 0.0
    limit = min(len(query), len(target))
    matches = 0
    total = 0
    for i in range(limit):
        qa = query[i]
        ta = target[i]
        if qa == "-":
            continue
        total += 1
        if ta != "-" and qa == ta:
            matches += 1
    if len(target) < len(query):
        for qa in query[limit:]:
            if qa == "-":
                continue
            total += 1
    return matches / total if total else 0.0


def _load_a3m(path: Path):
    """Return a list of dicts describing the alignment entries."""
    records = []
    header = None
    seq_lines = []
    with path.open() as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(seq_lines)
                    records.append(_make_record(header, seq))
                header = line[1:].strip()
                seq_lines = []
            else:
                seq_lines.append(line.strip())
    if header is not None:
        seq = "".join(seq_lines)
        records.append(_make_record(header, seq))
    return records


def _make_record(header: str, seq: str):
    parts = header.split(None, 1)
    rec_id = parts[0] if parts else ""
    rest = parts[1] if len(parts) > 1 else ""
    return {"id": rec_id, "rest": rest, "header": header, "seq": seq}


def _write_a3m(path: Path, records):
    with path.open("w") as handle:
        for rec in records:
            handle.write(f">{rec['header']}\n")
            handle.write(f"{rec['seq']}\n")


def _annotate_records_with_identity(records):
    if not records:
        return False
    query = _clean_alignment(records[0]["seq"])
    modified = False
    for rec in records:
        seq_clean = _clean_alignment(rec["seq"])
        identity = _compute_identity(query, seq_clean)
        identity_str = f"{IDENTITY_TAG}{identity:.3f}"

        rest_no_tag = IDENTITY_RE.sub("", rec["rest"]).strip()
        new_rest = " ".join(filter(None, [rest_no_tag, identity_str]))

        new_header = rec["id"]
        if new_rest:
            new_header = f"{rec['id']} {new_rest}"

        if new_header != rec["header"]:
            rec["header"] = new_header
            rec["rest"] = new_rest
            modified = True
    return modified


def annotate_a3m_file_with_plot_identity(a3m_path: Path):
    """Annotate an A3M file in-place using the same logic as the plot."""
    records = _load_a3m(a3m_path)
    if not records:
        return []
    if _annotate_records_with_identity(records):
        _write_a3m(a3m_path, records)
    return records


def plot_msa_v2(MSA_file_path, d_aa_id, path, plotTitle, sort_lines=True, dpi=100):
    msa_path = Path(MSA_file_path)
    records = annotate_a3m_file_with_plot_identity(msa_path)
    if not records:
        raise ValueError(f"No sequences found in {msa_path}")

    pp_MSA = [rec["seq"] for rec in records]
    seqQuery = _clean_alignment(pp_MSA[0])
    seqQueryNum = [d_aa_id[x] for x in seqQuery if x in d_aa_id]
    Ls = [len(seqQueryNum)]
    Ln = np.cumsum([0] + Ls)
    msaNum = toNum(pp_MSA, d_aa_id)
    gap = msaNum != d_aa_id["-"]
    query_clean = _clean_alignment(records[0]["seq"])
    identity_values = np.array([_compute_identity(query_clean, _clean_alignment(rec["seq"])) for rec in records])

    gapid = np.stack([gap[:, Ln[i]:Ln[i+1]].max(-1) for i in range(len(Ls))], -1)
    lines = []
    Nn = []

    for g in np.unique(gapid, axis=0):
        i = np.where((gapid == g).all(axis=-1))
        gap_ = gap[i]
        seqid = identity_values[i]
        non_gaps = gap_.astype(float)
        non_gaps[non_gaps == 0] = np.nan
        if sort_lines:
            order = seqid.argsort()
            lines_ = non_gaps[order] * seqid[order, None]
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
    return


def main():
    if len(sys.argv) < 2:
        print("Usage: python plot_big_msa.py <msa_path_without_extension|msa_file>", file=sys.stderr)
        sys.exit(1)

    input_arg = Path(sys.argv[1])

    if input_arg.suffix:
        msa_path = input_arg
        plot_title = input_arg.stem
        output_path = input_arg.with_suffix(".jpg")
    else:
        msa_path = input_arg.with_suffix(".fasta")
        plot_title = input_arg.name
        output_path = input_arg.with_suffix(".jpg")

    if not msa_path.exists():
        print(f"MSA file not found: {msa_path}", file=sys.stderr)
        sys.exit(1)

    plot_msa_v2(str(msa_path), d_aa_id, str(output_path), plot_title, sort_lines=True, dpi=150)


if __name__ == "__main__":
    main()
