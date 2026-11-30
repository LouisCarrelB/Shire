#!/usr/bin/env python3
"""
Annotate an A3M alignment with CAN/ALT metadata extracted from two MSA files
and generate coverage-style plots coloured by bit/residue values.
"""

from __future__ import annotations

import argparse
import hashlib
import shire_headers
import math
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from plot_big_msa import d_aa_id

ALPHABET_SET = set(d_aa_id.keys())

BIT_RES_RE = re.compile(r"bit/res=([\d.+\-Ee]+)", re.IGNORECASE)
BIT_ONLY_RE = re.compile(r"\bbit=([\d.+\-Ee]+)", re.IGNORECASE)
EVAL_RE = re.compile(r"e[- ]?value[:=]\s*([\d.+\-Ee]+)")
BIN_RE = re.compile(r"bin(?:_|/)?(?:CAN|ALT)?[:=]\s*([\d.+\-Ee]+)")
ALT_LABEL_RE = re.compile(r"\bALT(?:_(?:donor|acceptor|[MGX]_[MGX]))?\b", re.IGNORECASE)

METRIC_PATTERNS = {
    "bit": re.compile(r"\bbit=([\d.+\-Ee]+)", re.IGNORECASE),
    "bit_res": re.compile(r"bit/res=([\d.+\-Ee]+)", re.IGNORECASE),
    "evalue": re.compile(r"Evalue=([^\s()]+)", re.IGNORECASE),
    "evalue_non_hmm": re.compile(r"Evalue_non_hmm=([^\s()]+)", re.IGNORECASE),
}


@dataclass
class EntryInfo:
    bit_res: Optional[float] = None
    bit: Optional[float] = None
    e_value: Optional[str] = None
    bin_value: Optional[str] = None
    alt_label: Optional[str] = None
    header_desc: Optional[str] = None
    header_metrics: Optional[Dict[str, str]] = None


def _as_float(text: Optional[str]) -> Optional[float]:
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _base_id(seq_id: str) -> str:
    return seq_id.split(".", 1)[0]


def _extract_header_metrics(description: str) -> Dict[str, str]:
    metrics: Dict[str, str] = {}
    if not description:
        return metrics
    main_part = description.split("(", 1)[0]
    for key, pattern in METRIC_PATTERNS.items():
        match = pattern.search(main_part)
        if not match:
            match = pattern.search(description)
        if match:
            metrics[key] = match.group(1)
    return metrics


def _append_metric_annotations(annotations: List[str], entry: Optional[EntryInfo], prefix: str) -> None:
    if not entry:
        return
    metrics = entry.header_metrics or {}
    # Evalue_{CAN,ALT} (e-value de recrutement du a3m) retiré : trompeur (souvent
    # >1) et confondu avec l'e-value du filtre (hmmsearch vs seed). On ne garde que
    # bit_{prefix} / bit_res_{prefix}.
    mapping = (
        ("bit", f"bit_{prefix}"),
        ("bit_res", f"bit_res_{prefix}"),
    )
    for key, label in mapping:
        val = metrics.get(key)
        if val is not None:
            annotations.append(f"{label}={val}")


def extract_entry_info(record: SeqRecord) -> EntryInfo:
    desc = record.description or ""
    header_desc = desc
    if record.id and desc.startswith(record.id):
        header_desc = desc[len(record.id):].strip()
    header_desc = header_desc.strip()
    bit_res = _as_float(_search_first(desc, BIT_RES_RE))
    bit = _as_float(_search_first(desc, BIT_ONLY_RE))
    e_value = _search_first(desc, EVAL_RE)
    bin_value = _search_first(desc, BIN_RE)
    label_match = ALT_LABEL_RE.search(desc)
    alt_label = None
    if label_match:
        raw = label_match.group(0).upper()
        if raw == "ALT_DONOR":
            alt_label = "ALT_donor"
        elif raw == "ALT_ACCEPTOR":
            alt_label = "ALT_acceptor"
        elif raw.startswith("ALT_"):
            alt_label = raw
        else:
            alt_label = "ALT"
    metrics = _extract_header_metrics(header_desc)
    return EntryInfo(
        bit_res=bit_res,
        bit=bit,
        e_value=e_value,
        bin_value=bin_value,
        alt_label=alt_label,
        header_desc=header_desc or None,
        header_metrics=metrics or None,
    )


def _search_first(text: str, pattern: re.Pattern) -> Optional[str]:
    match = pattern.search(text)
    return match.group(1) if match else None


BIT_RES_FIELD_RE = re.compile(r"bit/res=([-+eE\d\.]+)", re.IGNORECASE)
BIT_ONLY_FIELD_RE = re.compile(r"\bbit=([-+eE\d\.]+)", re.IGNORECASE)


def load_msa_info(msa_path: Path) -> Dict[str, EntryInfo]:
    info_map: Dict[str, EntryInfo] = {}
    for record in SeqIO.parse(msa_path, "fasta"):
        entry = extract_entry_info(record)
        info_map.setdefault(record.id, entry)   # garder-premier: pas d'écrasement si id répété
        base = _base_id(record.id)
        info_map.setdefault(base, entry)

    with msa_path.open() as handle:
        for record in SeqIO.parse(handle, "fasta"):
            desc = record.description or ""
            bit_res_val = _as_float(_search_first(desc, BIT_RES_FIELD_RE))
            bit_val = _as_float(_search_first(desc, BIT_ONLY_FIELD_RE))
            for key in (record.id, _base_id(record.id)):
                entry = info_map.get(key)
                if not entry:
                    continue
                if entry.bit_res is None and bit_res_val is not None:
                    entry.bit_res = bit_res_val
                if entry.bit is None and bit_val is not None:
                    entry.bit = bit_val

    return info_map


def annotate_a3m(
    a3m_path: Path,
    out_path: Path,
    can_info: Dict[str, EntryInfo],
    alt_info: Dict[str, EntryInfo],
) -> None:
    def _uid(seq_lines: List[str]) -> str:
        s = "".join(seq_lines).replace("\n", "").replace("-", "").upper()
        return hashlib.sha1(s.encode()).hexdigest()[:8]

    def _flush(out, seq_id, original_desc, seq_lines):
        """Annote et écrit un record (header + séquence) une fois sa séquence lue."""
        if seq_id is None:
            return
        annotations = []
        base_id = _base_id(seq_id)
        can_entry = can_info.get(seq_id) or can_info.get(base_id)
        alt_entry = alt_info.get(seq_id) or alt_info.get(base_id)

        if can_entry and alt_entry:
            annotations.append("status=BOTH")
        elif can_entry:
            annotations.append("status=CAN")
        elif alt_entry:
            annotations.append("status=ALT")
        if alt_entry and alt_entry.alt_label:
            annotations.append(f"alt_label={alt_entry.alt_label}")

        # Evalue_{CAN,ALT} (e-value de recrutement) reste retiree : trompeuse.
        # En revanche bit_{prefix} / bit_res_{prefix} sont REQUIS : c'est ce que lit
        # _extract_bitres pour tracer MSA1_plot.png / MSA2_plot.png, donc les
        # profile_a3m_to_event.png. Sans eux le plot sort vide, sans message.
        # En mode cassette, reorganize_outputs les renomme en *_PRESENCE/*_ABSENCE.
        _append_metric_annotations(annotations, can_entry, "CAN")
        _append_metric_annotations(annotations, alt_entry, "ALT")

        # uid unique par séquence -> chaque record reste retrouvable même si son
        # id est répété (id INCHANGÉ, séquence différente -> uid différent).
        annotations.append(f"uid={_uid(seq_lines)}")

        # Drop any Shire field already in the header before writing ours: in
        # mode m Redistribution.py has written uid= into the descriptions, and
        # an alignment recycled from an earlier run arrives fully annotated.
        # Without this the same field lands twice, with different values.
        kept_desc = shire_headers.strip(original_desc).strip()
        new_desc = " ".join(filter(None, [kept_desc, " ".join(annotations)])).strip()
        out.write(f">{seq_id} {new_desc}\n" if new_desc else f">{seq_id}\n")
        for sl in seq_lines:
            out.write(sl)

    with a3m_path.open() as inp, out_path.open("w") as out:
        seq_id = None
        original_desc = ""
        seq_lines: List[str] = []
        for line in inp:
            if line.startswith(">"):
                _flush(out, seq_id, original_desc, seq_lines)
                header = line.rstrip("\n")
                parts = header[1:].split(None, 1)
                seq_id = parts[0]
                original_desc = parts[1] if len(parts) > 1 else ""
                seq_lines = []
            else:
                seq_lines.append(line)
        _flush(out, seq_id, original_desc, seq_lines)


BIT_CAN_RE = re.compile(r"bit_res_CAN=([-\d.+Ee]+)")
BIT_ALT_RE = re.compile(r"bit_res_ALT=([-\d.+Ee]+)")
BIT_CAN_ONLY_RE = re.compile(r"bit_CAN=([-\d.+Ee]+)")
BIT_ALT_ONLY_RE = re.compile(r"bit_ALT=([-\d.+Ee]+)")


def _identity_with_query(seq: str, query: str) -> float:
    matches = 0
    valid = 0
    for a, b in zip(seq, query):
        if a == "-" or b == "-":
            continue
        valid += 1
        if a == b:
            matches += 1
    return matches / valid if valid else 0.0


def _extract_bitres(description: str, key: str) -> Optional[float]:
    pattern = BIT_CAN_RE if key == "CAN" else BIT_ALT_RE
    match = pattern.search(description)
    if not match:
        return None
    try:
        return float(match.group(1))
    except ValueError:
        return None


def _strip_a3m_insertions(seq: str) -> str:
    """Remove lowercase A3M insertions and keep recognised symbols."""
    cleaned = []
    for ch in seq:
        if ch.islower():
            continue
        up = ch.upper()
        if up in ALPHABET_SET:
            cleaned.append(up)
    return "".join(cleaned)


def _seq_to_numeric(seq: str, seq_len: int) -> np.ndarray:
    """Convert a cleaned sequence string to numeric encoding of fixed length."""
    if len(seq) < seq_len:
        seq = seq + ("-" * (seq_len - len(seq)))
    elif len(seq) > seq_len:
        seq = seq[:seq_len]
    return np.fromiter((d_aa_id.get(ch, d_aa_id["X"]) for ch in seq), dtype=np.uint8, count=seq_len)


def plot_bitres_from_annotated(
    annotated_a3m_path: Path,
    key: str,
    out_path: Path,
    title: str,
    dpi: int = 200,
    max_plot_rows: int = 50000,
    max_plot_cells: int = 20000000,
    tmp_dir: Optional[Path] = None,
) -> None:
    # Pass 1: get dimensions without loading all records in memory.
    n_rows = 0
    seq_len = 0
    for rec in SeqIO.parse(annotated_a3m_path, "fasta"):
        cleaned = _strip_a3m_insertions(str(rec.seq))
        if n_rows == 0:
            seq_len = len(cleaned)
        n_rows += 1
    if n_rows == 0 or seq_len == 0:
        return

    max_rows_by_cells = max(1, max_plot_cells // max(seq_len, 1))
    plot_row_cap = max(1, min(max_plot_rows, max_rows_by_cells))
    if plot_row_cap < n_rows:
        print(
            f"[INFO] {key} plot downsampled: keeping {plot_row_cap}/{n_rows} rows "
            f"(seq_len={seq_len}, max_plot_cells={max_plot_cells})."
        )

    gap_code = d_aa_id["-"]
    chunk_size = 2048

    with tempfile.TemporaryDirectory(
        prefix="annot_plot_",
        dir=(str(tmp_dir) if tmp_dir else None),
    ) as tmp:
        tmp_path = Path(tmp)
        seq_path = tmp_path / "seqs.uint8.mmap"
        bit_path = tmp_path / f"bitres_{key}.float32.mmap"

        seq_mm = np.memmap(seq_path, dtype=np.uint8, mode="w+", shape=(n_rows, seq_len))
        bit_mm = np.memmap(bit_path, dtype=np.float32, mode="w+", shape=(n_rows,))
        bit_mm[:] = np.nan

        # Pass 2: write numeric sequences + bit/res to disk-backed arrays.
        row = 0
        for rec in SeqIO.parse(annotated_a3m_path, "fasta"):
            cleaned = _strip_a3m_insertions(str(rec.seq))
            seq_mm[row, :] = _seq_to_numeric(cleaned, seq_len)
            bit_val = _extract_bitres(rec.description, key)
            bit_mm[row] = np.float32(bit_val) if bit_val is not None else np.nan
            row += 1
        seq_mm.flush()
        bit_mm.flush()

        query = np.asarray(seq_mm[0, :], dtype=np.uint8)
        query_non_gap = query != gap_code
        seqid = np.zeros(n_rows, dtype=np.float32)

        # Compute identity in chunks to limit peak RAM.
        for start in range(0, n_rows, chunk_size):
            end = min(start + chunk_size, n_rows)
            block = np.asarray(seq_mm[start:end, :], dtype=np.uint8)
            valid = (block != gap_code) & query_non_gap[None, :]
            matches = (block == query[None, :]) & valid
            denom = valid.sum(axis=1)
            numer = matches.sum(axis=1)
            seqid[start:end] = np.divide(
                numer,
                denom,
                out=np.zeros_like(numer, dtype=np.float32),
                where=denom > 0,
            )

        finite_mask = np.isfinite(bit_mm)
        if not finite_mask.any():
            return

        sorted_idx = np.argsort(seqid)
        sorted_idx = sorted_idx[finite_mask[sorted_idx]]
        if sorted_idx.size == 0:
            return

        if sorted_idx.size > plot_row_cap:
            pick = np.linspace(0, sorted_idx.size - 1, num=plot_row_cap, dtype=int)
            selected = sorted_idx[pick]
        else:
            selected = sorted_idx

        n_plot = int(selected.size)
        matrix_path = tmp_path / f"matrix_{key}.float32.mmap"
        matrix_mm = np.memmap(matrix_path, dtype=np.float32, mode="w+", shape=(n_plot, seq_len))
        matrix_mm[:] = np.nan
        coverage = np.zeros(seq_len, dtype=np.int64)
        selected_bits = np.asarray(bit_mm[selected], dtype=np.float32)

        # Build the plotted matrix in chunks (disk-backed).
        for start in range(0, n_plot, chunk_size):
            end = min(start + chunk_size, n_plot)
            idx = selected[start:end]
            block = np.asarray(seq_mm[idx, :], dtype=np.uint8)
            non_gap = block != gap_code
            bits = selected_bits[start:end]
            block_matrix = np.where(non_gap, bits[:, None], np.nan).astype(np.float32)
            matrix_mm[start:end, :] = block_matrix
            coverage += non_gap.sum(axis=0)
        matrix_mm.flush()

        valid_values = selected_bits[np.isfinite(selected_bits)]
        if valid_values.size == 0:
            return

        cmap = plt.get_cmap("rainbow_r").copy()
        cmap.set_bad(color="lightgray")

        plt.figure(figsize=(15, 9), dpi=dpi)
        im = plt.imshow(matrix_mm, interpolation="nearest", aspect="auto", cmap=cmap)
        im.set_clim(vmin=np.min(valid_values), vmax=np.max(valid_values))
        plt.xlabel("Positions", fontsize=28)
        plt.ylabel("Sequences", fontsize=28)
        plt.title(title)
        cbar = plt.colorbar(im)
        cbar.set_label("bit/res", size=24)
        cbar.ax.tick_params(labelsize=20)

        plt.plot(coverage, color="black", linewidth=2)
        plt.rcParams["savefig.facecolor"] = "white"
        plt.xlim(0, seq_len)
        plt.ylim(0, n_plot)
        plt.tick_params(axis="y", labelsize=28)
        plt.tick_params(axis="x", labelsize=28)

        plt.tight_layout()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(out_path, dpi=300, format="png")
        plt.close()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Annotate an A3M file using CAN/ALT MSAs and produce bit/res plots."
    )
    parser.add_argument("--a3m", required=True, type=Path, help="Path to input A3M file.")
    parser.add_argument("--can_msa", required=True, type=Path, help="Canonical MSA FASTA.")
    parser.add_argument("--alt_msa", required=True, type=Path, help="Alternative MSA FASTA.")
    parser.add_argument("--out_a3m", required=True, type=Path, help="Annotated A3M output path.")
    parser.add_argument("--plot_can", required=True, type=Path, help="Output image for CAN plot.")
    parser.add_argument("--plot_alt", required=True, type=Path, help="Output image for ALT plot.")
    parser.add_argument("--dpi", type=int, default=200, help="Plot DPI (default: 200).")
    parser.add_argument(
        "--max_plot_rows",
        type=int,
        default=50000,
        help="Maximum number of rows to keep for plot rendering (default: 50000).",
    )
    parser.add_argument(
        "--max_plot_cells",
        type=int,
        default=20000000,
        help="Maximum total matrix cells for plotting (rows*columns, default: 20000000).",
    )
    parser.add_argument(
        "--tmp_dir",
        type=Path,
        default=None,
        help="Optional directory for temporary intermediate plot files.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    can_info = load_msa_info(args.can_msa)
    alt_info = load_msa_info(args.alt_msa)

    annotate_a3m(args.a3m, args.out_a3m, can_info, alt_info)

    plot_bitres_from_annotated(
        args.out_a3m,
        "CAN",
        args.plot_can,
        "Canonical MSA (bit/res)",
        dpi=args.dpi,
        max_plot_rows=args.max_plot_rows,
        max_plot_cells=args.max_plot_cells,
        tmp_dir=args.tmp_dir,
    )
    plot_bitres_from_annotated(
        args.out_a3m,
        "ALT",
        args.plot_alt,
        "Alternative MSA (bit/res)",
        dpi=args.dpi,
        max_plot_rows=args.max_plot_rows,
        max_plot_cells=args.max_plot_cells,
        tmp_dir=args.tmp_dir,
    )


if __name__ == "__main__":
    main()
