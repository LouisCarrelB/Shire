#!/usr/bin/env python3
"""Batch plotting of MSAs located under ENSG*/Shire/*/msa*_input directories.

This script traverses the structure rooted at --input-root (default:
/store/carrelbl/Irimia_last_version_backup), finds directories named
`msa_input` or `msas_input`, plots each alignment using plot_big_msa.plot_msa_v2,
and stores the resulting figures (and optional copies of the raw MSAs) under
MSA_omic_plot/ENSG*/<event>/.
"""

import argparse
import logging
import shutil
from pathlib import Path
from typing import Iterable, List, Tuple, Set

from plot_big_msa import d_aa_id, plot_msa_v2

SUPPORTED_EXTENSIONS = {
    ".a3m",
    ".fa",
    ".faa",
    ".fasta",
    ".fna",
    ".msa",
    ".aln",
    ".sto",
}


def iter_msa_directories(root: Path, names: Iterable[str]) -> Iterable[Path]:
    """Yield msa_input directories under ENSG*/Shire/*/."""
    seen: Set[Path] = set()
    for name in names:
        pattern = f"ENSG*/Shire/*/{name}"
        for path in root.glob(pattern):
            if path.is_dir():
                key = path.resolve()
                if key not in seen:
                    seen.add(key)
                    yield path


def collect_msa_files(msa_dir: Path) -> List[Path]:
    """Return list of alignment files inside msa_dir matching supported extensions."""
    files: List[Path] = []
    for file_path in msa_dir.rglob("*"):
        if file_path.is_file() and file_path.suffix.lower() in SUPPORTED_EXTENSIONS:
            files.append(file_path)
    return sorted(files)


def resolve_destination(msa_dir: Path, output_root: Path) -> Tuple[Path, str, str]:
    """Compute the output directory and identifiers for an msa directory."""
    parents = msa_dir.parents
    if len(parents) < 3 or parents[1].name != "Shire":
        raise ValueError(f"Unexpected directory structure for {msa_dir}")

    event_dir = parents[0]
    ensg_dir = parents[2]
    destination = output_root / ensg_dir.name / event_dir.name
    return destination, ensg_dir.name, event_dir.name


def plot_alignments(
    msa_files: Iterable[Path],
    destination: Path,
    identifiers: Tuple[str, str],
    copy_msa: bool,
    dpi: int,
    overwrite: bool,
) -> Tuple[int, int]:
    """Plot each MSA file and optionally copy it to the destination directory."""
    processed = 0
    skipped = 0
    destination.mkdir(parents=True, exist_ok=True)

    ensg_id, event_id = identifiers

    for msa_file in msa_files:
        plot_name = f"{msa_file.stem}.jpg"
        plot_path = destination / plot_name

        if plot_path.exists() and not overwrite:
            logging.info("Skip existing plot %s", plot_path)
            skipped += 1
            continue

        try:
            plot_title = f"{ensg_id} | {event_id} | {msa_file.stem}"
            plot_msa_v2(str(msa_file), d_aa_id, str(plot_path), plot_title, sort_lines=True, dpi=dpi)
            processed += 1
        except Exception as exc:  # pylint: disable=broad-except
            logging.exception("Failed to plot %s: %s", msa_file, exc)
            continue

        if copy_msa:
            target_msa = destination / msa_file.name
            if target_msa.exists() and not overwrite:
                logging.debug("Keep existing MSA copy %s", target_msa)
            else:
                shutil.copy2(msa_file, target_msa)

    return processed, skipped


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Batch plot MSAs into MSA_omic_plot structure.")
    parser.add_argument(
        "--input-root",
        type=Path,
        default=Path("/store/carrelbl/Irimia_last_version_backup"),
        help="Root directory containing ENSG*/Shire/*/msa*_input folders.",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=Path("MSA_omic_plot"),
        help="Destination root for generated plots and copied MSAs.",
    )
    parser.add_argument(
        "--no-copy",
        action="store_true",
        help="Do not copy the original MSA files alongside the plots.",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=150,
        help="DPI to use for generated plots.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Recompute plots even if the JPG already exists.",
    )
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help="Logging verbosity.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=getattr(logging, args.log_level.upper()), format="%(levelname)s: %(message)s")

    input_root = args.input_root.expanduser().resolve()
    output_root = args.output_root.expanduser()
    names = ("msa_input", "msas_input")

    if not input_root.exists():
        raise FileNotFoundError(f"Input root does not exist: {input_root}")

    total_plotted = 0
    total_skipped = 0
    total_dirs = 0

    for msa_dir in iter_msa_directories(input_root, names):
        total_dirs += 1
        msa_files = collect_msa_files(msa_dir)
        if not msa_files:
            logging.debug("No MSA files found in %s", msa_dir)
            continue

        destination, ensg_id, event_id = resolve_destination(msa_dir, output_root)
        logging.info("Processing %s | %s (%d files)", ensg_id, event_id, len(msa_files))
        processed, skipped = plot_alignments(
            msa_files,
            destination,
            (ensg_id, event_id),
            copy_msa=not args.no_copy,
            dpi=args.dpi,
            overwrite=args.overwrite,
        )
        total_plotted += processed
        total_skipped += skipped

    logging.info(
        "Done. Directories scanned: %d | Plots generated: %d | Plots skipped: %d",
        total_dirs,
        total_plotted,
        total_skipped,
    )


if __name__ == "__main__":
    main()
