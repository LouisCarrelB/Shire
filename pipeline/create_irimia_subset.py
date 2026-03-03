#!/usr/bin/env python3
from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path
from typing import Iterable, List, Sequence, Tuple

DONE_PATTERN = re.compile(r"Done:\s+(ENSG\d+)\s*/\s*(HsaEX\d+)", re.IGNORECASE)
MSA_DIR_NAME = "msas_input"
LOGO_SOURCE_SUBPATH = Path("New_alignement") / "exclusif_paths"
LOGO_FILENAMES = ("cassette_seed.png", "cassette_full.png")


def extract_done_pairs(log_file: Path) -> List[Tuple[str, str]]:
    pairs: List[Tuple[str, str]] = []
    seen: set[Tuple[str, str]] = set()

    with log_file.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            match = DONE_PATTERN.search(line)
            if not match:
                continue
            pair = (match.group(1), match.group(2))
            if pair in seen:
                continue
            seen.add(pair)
            pairs.append(pair)
    return pairs


def ensure_not_nested(src_root: Path, dest_root: Path) -> None:
    try:
        src_root.relative_to(dest_root)
    except ValueError:
        pass
    else:
        raise ValueError("Destination root cannot contain the source root.")


def copy_tree(source: Path, destination: Path, *, dry_run: bool) -> None:
    if dry_run:
        return
    if destination.exists():
        shutil.rmtree(destination)
    shutil.copytree(source, destination)


def copy_files(files: Sequence[Tuple[Path, Path]], *, dry_run: bool) -> None:
    if dry_run:
        return
    for src, dst in files:
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)


def process_pair(
    ensg: str,
    hsa: str,
    *,
    source_root: Path,
    dest_root: Path,
    dry_run: bool,
) -> Tuple[bool, List[str]]:
    warnings: List[str] = []
    source_dir = source_root / ensg / "Shire" / hsa
    if not source_dir.exists():
        warnings.append(f"missing source directory: {source_dir}")
        return False, warnings

    target_dir = dest_root / ensg / "Shire" / hsa
    target_dir.mkdir(parents=True, exist_ok=True)

    msa_source = source_dir / MSA_DIR_NAME
    if msa_source.exists():
        copy_tree(msa_source, target_dir / MSA_DIR_NAME, dry_run=dry_run)
    else:
        warnings.append(f"missing {MSA_DIR_NAME} for {ensg} / {hsa}")

    logo_source_dir = source_dir / LOGO_SOURCE_SUBPATH
    if logo_source_dir.exists():
        files_to_copy: List[Tuple[Path, Path]] = []
        for name in LOGO_FILENAMES:
            logo_source = logo_source_dir / name
            if not logo_source.exists():
                warnings.append(f"missing logo file {logo_source}")
                continue
            files_to_copy.append((logo_source, (target_dir / "logo" / name)))
        if files_to_copy:
            copy_files(files_to_copy, dry_run=dry_run)
    else:
        warnings.append(f"missing logo directory for {ensg} / {hsa}")

    return True, warnings


def run(
    *,
    log_file: Path,
    source_root: Path,
    dest_root: Path,
    dry_run: bool,
) -> None:
    if not log_file.exists():
        raise FileNotFoundError(f"Log file not found: {log_file}")
    if not source_root.exists():
        raise FileNotFoundError(f"Source root not found: {source_root}")
    ensure_not_nested(source_root, dest_root)
    dest_root.mkdir(parents=True, exist_ok=True)

    pairs = extract_done_pairs(log_file)
    print(f"Found {len(pairs)} Done entries in {log_file}")

    processed = 0
    for ensg, hsa in pairs:
        print(f"Processing {ensg} / {hsa} ...")
        success, warnings = process_pair(
            ensg,
            hsa,
            source_root=source_root,
            dest_root=dest_root,
            dry_run=dry_run,
        )
        if success:
            processed += 1
        for warning in warnings:
            print(f"  warning: {warning}")

    print(f"Completed {processed} entries. Output written to {dest_root}")
    if dry_run:
        print("Dry run enabled: no files were copied.")


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build a subset of Irimia data for Done events."
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("log") / "length_no_gaps_context_no_gaps.txt",
        help="Path to the file containing Done entries.",
    )
    parser.add_argument(
        "--source-root",
        type=Path,
        default=Path("/store/carrelbl/Irimia_last_version_v2"),
        help="Root directory of the full Irimia dataset.",
    )
    parser.add_argument(
        "--dest-root",
        type=Path,
        default=Path("/store/carrelbl/Irimia_last_version_v2_subset"),
        help="Destination directory for the subset.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show the planned actions without copying files.",
    )
    return parser.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)
    run(
        log_file=args.log_file,
        source_root=args.source_root,
        dest_root=args.dest_root,
        dry_run=args.dry_run,
    )


if __name__ == "__main__":
    main()
