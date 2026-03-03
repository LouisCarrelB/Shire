#!/usr/bin/env python3
# -*- coding: ascii -*-
"""
Build a table of sequence lengths (without gaps) for ENSG0* sequences.

Scans:
  <root>/ENSG*/Shire/<event>/New_alignement/**/concatenated_*.fasta

Outputs one row per event with columns:
  GeneID, EventID, donor, exons, acceptor
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import matplotlib.pyplot as plt


DEFAULT_ROOT = Path("/store/carrelbl/Irimia_micro_exons/Irimia_last_version_v9")
DONOR_NAME = "concatenated_donor.fasta"
ACCEPTOR_NAME = "concatenated_acceptor.fasta"
EXONS_NAME = "concatenated_event_not_extand_after_ali.fasta"
DONOR_AFTER_NAME = "concatenated_donor_after_ali.fasta"
ACCEPTOR_AFTER_NAME = "concatenated_acceptor_after_ali.fasta"
EXONS_AFTER_NAMES = ("concatenated_event.fasta",)


def iter_fasta_records(path: Path) -> Iterable[Tuple[str, str]]:
    header: Optional[str] = None
    seq_parts: List[str] = []
    for line in path.read_text().splitlines():
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(seq_parts)
            header = line[1:].strip()
            seq_parts = []
        else:
            seq_parts.append(line.strip())
    if header is not None:
        yield header, "".join(seq_parts)


def seq_len_without_gaps(seq: str) -> int:
    return len(seq.replace("-", ""))


def find_length_in_files(files: Iterable[Path], id_prefix: str) -> Optional[int]:
    for path in files:
        lengths: List[int] = []
        for header, seq in iter_fasta_records(path):
            seq_id = header.split()[0]
            if seq_id.startswith(id_prefix):
                lengths.append(seq_len_without_gaps(seq))
        if lengths:
            if len(lengths) > 1:
                print(
                    f"[WARN] Multiple {id_prefix} records in {path}; using max length.",
                    file=sys.stderr,
                )
            return max(lengths)
    return None


def collect_event_lengths(
    event_dir: Path,
    id_prefix: str,
    donor_name: str,
    exons_names: Sequence[str],
    acceptor_name: str,
) -> Tuple[Optional[int], Optional[int], Optional[int]]:
    donor_files = sorted(event_dir.glob(f"New_alignement/**/{donor_name}"))
    acceptor_files = sorted(event_dir.glob(f"New_alignement/**/{acceptor_name}"))
    exons_files: List[Path] = []
    for exons_name in exons_names:
        exons_files.extend(event_dir.glob(f"New_alignement/**/{exons_name}"))
    exons_files = sorted(exons_files)

    donor_len = find_length_in_files(donor_files, id_prefix)
    exons_len = find_length_in_files(exons_files, id_prefix)
    acceptor_len = find_length_in_files(acceptor_files, id_prefix)
    return donor_len, exons_len, acceptor_len


def iter_events(root: Path) -> Iterable[Tuple[str, str, Path]]:
    for ensg_dir in sorted(root.glob("ENSG*")):
        if not ensg_dir.is_dir():
            continue
        shire_dir = ensg_dir / "Shire"
        if not shire_dir.is_dir():
            continue
        for event_dir in sorted(p for p in shire_dir.iterdir() if p.is_dir()):
            yield ensg_dir.name, event_dir.name, event_dir


def _bin_ranges(values: Sequence[int], n_bins: int) -> List[Tuple[int, int]]:
    min_v = min(values)
    max_v = max(values)
    if min_v == max_v:
        return [(min_v, max_v)]
    n_bins = max(1, n_bins)
    width = int(math.ceil((max_v - min_v + 1) / n_bins))
    bins: List[Tuple[int, int]] = []
    start = min_v
    while start <= max_v:
        end = min(start + width - 1, max_v)
        bins.append((start, end))
        start = end + 1
    return bins


def _label_for_bin(bin_range: Tuple[int, int]) -> str:
    start, end = bin_range
    return f"{start}" if start == end else f"{start}-{end}"


def _assign_bin(value: int, bins: Sequence[Tuple[int, int]]) -> str:
    for start, end in bins:
        if start <= value <= end:
            return _label_for_bin((start, end))
    return _label_for_bin(bins[-1])


def plot_parallel_lines_colored(
    rows: Sequence[Tuple[str, str, str, str, str]],
    output_svg: Path,
    *,
    title: str | None = None,
) -> None:
    data: List[Tuple[int, int, int]] = []
    for _, _, donor, exons, acceptor in rows:
        if not donor or not exons or not acceptor:
            continue
        try:
            data.append((int(donor), int(exons), int(acceptor)))
        except ValueError:
            continue

    if not data:
        print(f"[WARN] No complete rows for parallel plot: {output_svg}")
        return

    donor_vals = [d for d, _, _ in data]
    exons_vals = [e for _, e, _ in data]
    acceptor_vals = [a for _, _, a in data]

    fig, ax = plt.subplots(figsize=(10, 6))
    x_positions = [0.0, 1.0, 2.0]

    cmap = plt.get_cmap("viridis")
    exons_min = min(exons_vals)
    exons_max = max(exons_vals)
    exons_range = max(1, exons_max - exons_min)
    for d, e, a in data:
        color = cmap((e - exons_min) / exons_range)
        ax.plot(
            x_positions,
            [d, e, a],
            color=color,
            alpha=0.35,
            lw=0.8,
            solid_capstyle="round",
        )

    ax.set_xlim(-0.2, 2.2)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(["donor", "exons", "acceptor"])
    ax.set_ylabel("Length")
    ax.grid(axis="y", linestyle="--", alpha=0.2)
    ax.set_title("")

    output_svg = output_svg.with_suffix(".svg")
    fig.savefig(output_svg, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] wrote parallel plot: {output_svg}")


def plot_parallel_lines_neutral(
    rows: Sequence[Tuple[str, str, str, str, str]],
    output_svg: Path,
    *,
    title: str | None = None,
) -> None:
    data: List[Tuple[int, int, int]] = []
    for _, _, donor, exons, acceptor in rows:
        if not donor or not exons or not acceptor:
            continue
        try:
            data.append((int(donor), int(exons), int(acceptor)))
        except ValueError:
            continue

    if not data:
        print(f"[WARN] No complete rows for parallel plot: {output_svg}")
        return

    donor_vals = [d for d, _, _ in data]
    exons_vals = [e for _, e, _ in data]
    acceptor_vals = [a for _, _, a in data]

    fig, ax = plt.subplots(figsize=(10, 6))
    x_positions = [0.0, 1.0, 2.0]

    for d, e, a in data:
        ax.plot(
            x_positions,
            [d, e, a],
            color="#222222",
            alpha=0.08,
            lw=0.7,
            solid_capstyle="round",
        )

    medians = [
        float(sorted(donor_vals)[len(donor_vals) // 2]),
        float(sorted(exons_vals)[len(exons_vals) // 2]),
        float(sorted(acceptor_vals)[len(acceptor_vals) // 2]),
    ]
    ax.plot(x_positions, medians, color="#111111", lw=2.2, solid_capstyle="round")
    for x, y in zip(x_positions, medians):
        ax.text(x, y, f"{y:.0f}", ha="center", va="bottom", fontsize=8, color="#111111")

    ax.set_xlim(-0.2, 2.2)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(["donor", "exons", "acceptor"])
    ax.set_ylabel("Length")
    ax.text(0.98, 0.96, f"n={len(data)}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_alpha(0.4)
    ax.spines["bottom"].set_alpha(0.4)
    ax.set_title("")

    output_svg = output_svg.with_suffix(".svg")
    fig.savefig(output_svg, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] wrote parallel plot: {output_svg}")


def build_table(
    root: Path,
    id_prefix: str,
    donor_name: str,
    exons_names: Sequence[str],
    acceptor_name: str,
) -> List[Tuple[str, str, str, str, str]]:
    rows: List[Tuple[str, str, str, str, str]] = []
    for gene_id, event_id, event_dir in iter_events(root):
        donor_len, exons_len, acceptor_len = collect_event_lengths(
            event_dir,
            id_prefix,
            donor_name,
            exons_names,
            acceptor_name,
        )
        if donor_len is None and exons_len is None and acceptor_len is None:
            continue
        rows.append(
            (
                gene_id,
                event_id,
                "" if donor_len is None else str(donor_len),
                "" if exons_len is None else str(exons_len),
                "" if acceptor_len is None else str(acceptor_len),
            )
        )
    return rows


def write_table(out_path: Path, rows: Sequence[Tuple[str, str, str, str, str]]) -> None:
    with out_path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["GeneID", "EventID", "donor", "exons", "acceptor"])
        writer.writerows(rows)
    print(f"[OK] wrote {out_path} ({len(rows)} events)")


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description="Compute ENSG0* sequence lengths (no gaps) for donor/exons/acceptor per event."
    )
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT, help="Root Irimia dataset path.")
    ap.add_argument(
        "--out",
        type=Path,
        default=Path("length_donor_acc_exons.csv"),
        help="Output CSV path.",
    )
    ap.add_argument(
        "--out-after",
        type=Path,
        default=None,
        help=(
            "Output CSV path for *_after_ali files. "
            "Default: derive from --out (e.g., omic_after_ali.csv)."
        ),
    )
    ap.add_argument(
        "--id-prefix",
        default="ENSG0",
        help="Sequence ID prefix to keep (default: ENSG0).",
    )
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    root = args.root
    if not root.exists():
        raise SystemExit(f"Root not found: {root}")

    out_after = (
        args.out_after
        if args.out_after is not None
        else args.out.with_suffix("").with_name(args.out.stem + "_after_ali.csv")
    )

    rows = build_table(root, args.id_prefix, DONOR_NAME, (EXONS_NAME,), ACCEPTOR_NAME)
    if rows:
        write_table(args.out, rows)
        plot_parallel_lines_colored(
            rows,
            args.out.with_suffix("").with_name(args.out.stem + "_parallel_color.svg"),
            title="donor / exons / acceptor",
        )
        plot_parallel_lines_neutral(
            rows,
            args.out.with_suffix("").with_name(args.out.stem + "_parallel_neutral.svg"),
            title="donor / exons / acceptor",
        )
    else:
        print("[WARN] No data for base table.")

    rows_after = build_table(
        root,
        args.id_prefix,
        DONOR_NAME,
        EXONS_AFTER_NAMES,
        ACCEPTOR_NAME,
    )
    if rows_after:
        write_table(out_after, rows_after)
        plot_parallel_lines_colored(
            rows_after,
            out_after.with_suffix("").with_name(out_after.stem + "_parallel_color.svg"),
            title="donor_after_ali / exons / acceptor_after_ali",
        )
        plot_parallel_lines_neutral(
            rows_after,
            out_after.with_suffix("").with_name(out_after.stem + "_parallel_neutral.svg"),
            title="donor_after_ali / exons / acceptor_after_ali",
        )
    else:
        print("[WARN] No data for after_ali table.")

if __name__ == "__main__":
    main()
