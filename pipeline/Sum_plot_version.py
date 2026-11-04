#!/usr/bin/env python3
"""
Sum_plot_version.py

Pour chaque gène/événement dans base_dir/{GENE}/Shire/{N}/ :
  - Heatmap bit/res (CAN_expanded.fasta + ALT_expanded.fasta)
  - Arbre phylogénétique coloré par grand clade du vivant

Sortie : {output_dir}/{GENE}/{N}/CAN_bitscore.jpg, ALT_bitscore.jpg, tree_by_clade.png
"""

import argparse
import os
import re
import sys
from glob import glob
from pathlib import Path

os.environ["QT_QPA_PLATFORM"] = "offscreen"

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from ete3 import Tree, TreeStyle, NodeStyle, TextFace, RectFace

# ---------------------------------------------------------------------------
# Amino-acid alphabet (same as plot_big_msa.py)
# ---------------------------------------------------------------------------
_ALPH = list("ACDEFGHIKLMNPQRSTVWY-XBZUJacdefghiklmnpqrstvwyxbzuj")
_d_aa_id = {}
for _ch in _ALPH:
    _up = _ch.upper()
    if _up not in _d_aa_id:
        _d_aa_id[_up] = len(_d_aa_id) + 1
_ALPHABET_SET = set(_d_aa_id.keys())
_GAP_ID = _d_aa_id["-"]

_BITSCORE_RE = re.compile(r"bit/res=([0-9.]+)")


# ---------------------------------------------------------------------------
# Sequence utilities (from plot_big_msa.py)
# ---------------------------------------------------------------------------

def _clean_alignment(seq: str) -> str:
    """Uppercase, drop lowercase A3M insertions, keep recognised symbols."""
    out = []
    for ch in seq:
        if ch == "-":
            out.append("-")
        elif ch.islower():
            continue  # A3M insertion — skip
        else:
            up = ch.upper()
            if up in _ALPHABET_SET:
                out.append(up)
    return "".join(out)


def _to_num(seqs):
    result = []
    for s in seqs:
        clean = _clean_alignment(s)
        result.append([_d_aa_id.get(c, _GAP_ID) for c in clean])
    return np.array(result)


# ---------------------------------------------------------------------------
# FASTA parsing with bit/res extraction
# ---------------------------------------------------------------------------

def parse_bitscore_fasta(fasta_path: str):
    """Return list of {id, bit_per_res, seq} for every record in fasta_path."""
    records = []
    header = None
    seq_lines = []
    with open(fasta_path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(_make_rec(header, "".join(seq_lines)))
                header = line[1:].strip()
                seq_lines = []
            else:
                seq_lines.append(line.strip())
    if header is not None:
        records.append(_make_rec(header, "".join(seq_lines)))
    return records


def _make_rec(header: str, seq: str):
    parts = header.split(None, 1)
    rec_id = parts[0] if parts else ""
    rest = parts[1] if len(parts) > 1 else ""
    m = _BITSCORE_RE.search(rest)
    bit_per_res = float(m.group(1)) if m else 0.0
    return {"id": rec_id, "bit_per_res": bit_per_res, "seq": seq}


# ---------------------------------------------------------------------------
# Heatmap bit/res
# ---------------------------------------------------------------------------

def plot_bitscore_heatmap(fasta_path: str, output_path: str, title: str,
                          sort_by_score: bool = True, dpi: int = 150):
    records = parse_bitscore_fasta(fasta_path)
    if not records:
        print(f"  [skip] no sequences in {fasta_path}", file=sys.stderr)
        return

    seqs = [r["seq"] for r in records]
    scores = np.array([r["bit_per_res"] for r in records])

    # query coordinates = first sequence
    query_clean = _clean_alignment(seqs[0])
    Ls = [len(query_clean)]
    Ln = np.cumsum([0] + Ls)

    msa_num = _to_num(seqs)
    # pad/trim all rows to query length
    q_len = Ln[-1]
    if msa_num.shape[1] < q_len:
        pad = np.full((msa_num.shape[0], q_len - msa_num.shape[1]), _GAP_ID)
        msa_num = np.hstack([msa_num, pad])
    elif msa_num.shape[1] > q_len:
        msa_num = msa_num[:, :q_len]

    gap_mask = msa_num != _GAP_ID  # True where residue present

    # group sequences by gap pattern (one segment here)
    gapid = np.stack([gap_mask[:, Ln[i]:Ln[i+1]].max(-1) for i in range(len(Ls))], -1)

    lines = []
    Nn = []
    for g in np.unique(gapid, axis=0):
        idx = np.where((gapid == g).all(axis=-1))[0]
        gap_ = gap_mask[idx].astype(float)
        gap_[gap_ == 0] = np.nan
        sc = scores[idx]
        if sort_by_score:
            order = sc.argsort()
            lines_ = gap_[order] * sc[order, None]
        else:
            lines_ = gap_[::-1] * sc[::-1, None]
        Nn.append(len(lines_))
        lines.append(lines_)

    Nn = np.cumsum(np.append(0, Nn))
    lines = np.concatenate(lines, 0)
    vmax = np.nanmax(lines) if np.any(~np.isnan(lines)) else 1.0

    fig, ax = plt.subplots(figsize=(15, 9), dpi=dpi)
    im = ax.imshow(
        lines,
        interpolation="nearest",
        aspect="auto",
        cmap="plasma",
        vmin=0,
        vmax=vmax,
        origin="lower",
        extent=(0, lines.shape[1], 0, lines.shape[0]),
    )
    for i in Ln[1:-1]:
        ax.axvline(i, color="black", linewidth=0.8)
    for j in Nn[1:-1]:
        ax.axhline(j, color="black", linewidth=0.8)

    coverage = (~np.isnan(lines)).sum(0)
    ax.plot(coverage, color="black", linewidth=1.2)

    ax.set_xlim(0, lines.shape[1])
    ax.set_ylim(0, lines.shape[0])
    ax.set_xlabel("Positions", fontsize=22)
    ax.set_ylabel("Sequences", fontsize=22)
    ax.tick_params(labelsize=16)
    ax.set_title(title, fontsize=18)

    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("bit/residue", size=20)
    cbar.ax.tick_params(labelsize=16)

    fig.savefig(output_path, dpi=300, format="jpg", facecolor="white")
    plt.close(fig)
    print(f"  -> {output_path}")


# ---------------------------------------------------------------------------
# Clade inference from taxo_otol
# ---------------------------------------------------------------------------

_CLADE_COLORS = {
    "Mammalia":       "#e63946",
    "Aves":           "#f4a261",
    "Reptilia":       "#e9c46a",
    "Amphibia":       "#2a9d8f",
    "Actinopteri":    "#264653",
    "Chondrichthyes": "#457b9d",
    "Insecta":        "#a8dadc",
    "Arachnida":      "#6a994e",
    "Crustacea":      "#a7c957",
    "Mollusca":       "#606c38",
    "Echinodermata":  "#dda15e",
    "Nematoda":       "#bc6c25",
    "Other Animalia": "#ccd5ae",
    "Fungi":          "#9d4edd",
    "Plantae":        "#48cae4",
    "Other Eukaryota":"#adb5bd",
    "Unknown":        "#dee2e6",
}


def infer_detail_clade(taxo_str: str) -> str:
    """Infer major clade from semicolon-separated taxo_otol lineage."""
    if not taxo_str or str(taxo_str).strip().lower() in ("nan", "unknown", ""):
        return "Unknown"
    toks = set(t.strip().lower() for t in str(taxo_str).split(";") if t.strip())
    if "mammalia" in toks:
        return "Mammalia"
    if "aves" in toks:
        return "Aves"
    if any(k in toks for k in ("lepidosauria", "squamata", "archelosauria")):
        return "Reptilia"
    if "amphibia" in toks:
        return "Amphibia"
    if any(k in toks for k in ("actinopteri", "actinopterygii")):
        return "Actinopteri"
    if "chondrichthyes" in toks:
        return "Chondrichthyes"
    if any(k in toks for k in ("insecta", "hexapoda")):
        return "Insecta"
    if "arachnida" in toks:
        return "Arachnida"
    if any(k in toks for k in ("malacostraca", "crustacea")):
        return "Crustacea"
    if "mollusca" in toks:
        return "Mollusca"
    if "echinodermata" in toks:
        return "Echinodermata"
    if "nematoda" in toks:
        return "Nematoda"
    if any(k in toks for k in ("metazoa", "animalia")):
        return "Other Animalia"
    if any(k in toks for k in ("ascomycota", "basidiomycota", "fungi")):
        return "Fungi"
    if any(k in toks for k in ("streptophyta", "embryophyta", "plantae", "viridiplantae")):
        return "Plantae"
    if "eukaryota" in toks:
        return "Other Eukaryota"
    return "Unknown"


def _load_species_clade_map(ott_csv: str) -> dict:
    """Return {species_name_lower: clade_str} from species_to_ott.csv."""
    df = pd.read_csv(ott_csv, sep="\t", dtype=str)
    mapping = {}
    for _, row in df.iterrows():
        sp = str(row.get("Species", "")).strip()
        taxo = str(row.get("taxo_otol", "")).strip()
        if sp:
            mapping[sp.lower()] = infer_detail_clade(taxo)
            # also store with spaces replaced by underscores (tree leaf names may vary)
            mapping[sp.lower().replace(" ", "_")] = infer_detail_clade(taxo)
    return mapping


# ---------------------------------------------------------------------------
# Tree rendering by clade
# ---------------------------------------------------------------------------

def render_tree_by_clade(newick_file: str, ott_csv: str, output_path: str,
                         leaf_font_size: int = 300, legend_font_size: int = 800,
                         dpi: int = 300):
    tree = Tree(newick_file, format=1)
    n_leaves = len(tree.get_leaves())

    # branch width scales with number of leaves
    min_w, max_w, scale = 20, 150, 2000
    frac = min(1.0, n_leaves / scale)
    branch_w = int(min_w + (max_w - min_w) * frac)

    species_clade = _load_species_clade_map(ott_csv)

    # collect which clades are actually present
    present_clades = set()
    for leaf in tree.get_leaves():
        key = leaf.name.strip().lower().replace(" ", "_")
        clade = species_clade.get(key) or species_clade.get(leaf.name.strip().lower(), "Unknown")
        present_clades.add(clade)

    # style all nodes
    for node in tree.traverse():
        ns = NodeStyle()
        ns["size"] = 0
        ns["vt_line_width"] = ns["hz_line_width"] = branch_w

        if node.is_leaf():
            key = node.name.strip().lower().replace(" ", "_")
            clade = species_clade.get(key) or species_clade.get(node.name.strip().lower(), "Unknown")
            color = _CLADE_COLORS.get(clade, _CLADE_COLORS["Unknown"])
            ns["fgcolor"] = ns["vt_line_color"] = ns["hz_line_color"] = color
        else:
            ns["fgcolor"] = ns["vt_line_color"] = ns["hz_line_color"] = "#888888"

        node.set_style(ns)

    # leaf labels
    for leaf in tree.get_leaves():
        lf = TextFace(leaf.name, fsize=leaf_font_size)
        leaf.add_face(lf, column=0, position="branch-right")

    # tree style + legend
    ts = TreeStyle()
    ts.mode = "c"
    ts.show_leaf_name = False
    ts.title.add_face(TextFace("Phylogenetic tree (clade)", fsize=leaf_font_size), column=0)
    ts.title.add_face(TextFace("  Legend:", fsize=legend_font_size), column=0)

    for clade in [c for c in _CLADE_COLORS if c in present_clades]:
        color = _CLADE_COLORS[clade]
        rect = RectFace(legend_font_size * 0.8, legend_font_size * 0.8,
                        fgcolor=color, bgcolor=color)
        txt = TextFace(f"  {clade}", fsize=legend_font_size)
        ts.title.add_face(rect, column=0)
        ts.title.add_face(txt, column=0)

    width = min(max(2000, n_leaves * 10), 12000)
    tree.render(output_path, w=width, tree_style=ts, dpi=dpi)
    print(f"  -> {output_path}")


# ---------------------------------------------------------------------------
# Per-event processing
# ---------------------------------------------------------------------------

def process_event(event_dir: Path, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)

    can_fasta = event_dir / "MSA_output" / "expanded" / "CAN_expanded.fasta"
    alt_fasta = event_dir / "MSA_output" / "expanded" / "ALT_expanded.fasta"
    tree_nwk  = event_dir / "phylogeny" / "tree.nwk"
    ott_csv   = event_dir / "phylogeny" / "species_to_ott.csv"

    gene = event_dir.parts[-3]   # ENSG...
    event = event_dir.parts[-1]  # 1, 2, ...

    if can_fasta.exists():
        plot_bitscore_heatmap(
            str(can_fasta),
            str(out_dir / "CAN_bitscore.jpg"),
            title=f"{gene} / event {event} — CAN bit/res",
        )
    else:
        print(f"  [skip] CAN fasta not found: {can_fasta}", file=sys.stderr)

    if alt_fasta.exists():
        plot_bitscore_heatmap(
            str(alt_fasta),
            str(out_dir / "ALT_bitscore.jpg"),
            title=f"{gene} / event {event} — ALT bit/res",
        )
    else:
        print(f"  [skip] ALT fasta not found: {alt_fasta}", file=sys.stderr)

    if tree_nwk.exists() and ott_csv.exists():
        render_tree_by_clade(
            str(tree_nwk),
            str(ott_csv),
            str(out_dir / "tree_by_clade.png"),
        )
    else:
        print(f"  [skip] tree or ott_csv not found in {event_dir / 'phylogeny'}", file=sys.stderr)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Generate bit/res heatmaps and clade-coloured trees per gene."
    )
    parser.add_argument("base_dir", help="Root folder containing ENSG.../Shire/N/ subfolders")
    parser.add_argument(
        "--output", "-o", default=None,
        help="Output directory (default: base_dir/Sum_plot_version/)"
    )
    args = parser.parse_args()

    base_dir = Path(args.base_dir)
    if not base_dir.is_dir():
        sys.exit(f"base_dir not found: {base_dir}")

    out_base = Path(args.output) if args.output else base_dir / "Sum_plot_version"

    # discover gene folders
    gene_dirs = sorted(p for p in base_dir.iterdir() if p.is_dir() and p.name != "Sum_plot_version")
    print(f"Found {len(gene_dirs)} gene folders under {base_dir}")

    for gene_dir in gene_dirs:
        shire = gene_dir / "Shire"
        if not shire.is_dir():
            continue
        event_dirs = sorted(shire.iterdir())
        for event_dir in event_dirs:
            if not event_dir.is_dir():
                continue
            out_dir = out_base / gene_dir.name / event_dir.name
            print(f"\n[{gene_dir.name}/{event_dir.name}]")
            process_event(event_dir, out_dir)

    print("\nDone.")


if __name__ == "__main__":
    main()
