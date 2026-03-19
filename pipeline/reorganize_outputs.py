#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
from pathlib import Path
from typing import Optional, Sequence

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")



def sanitize_component(value: Optional[str], fallback: str) -> str:
    raw = (value or "").strip() or fallback
    safe = raw.replace("/", "_").replace("\\", "_")
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", safe)
    safe = safe.strip("._")
    return safe or fallback


def parse_info_file(info_path: Path) -> tuple[Optional[str], Optional[str]]:
    gene_id = None
    transcript_id = None
    if not info_path.exists():
        return gene_id, transcript_id

    for line in info_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("GeneID:"):
            gene_id = line.split(":", 1)[1].strip()
        elif line.startswith("TranscriptID:"):
            transcript_id = line.split(":", 1)[1].strip()
    return gene_id, transcript_id


def ensure_clean_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def first_existing(base_dir: Path, candidates: Sequence[str]) -> Optional[Path]:
    for candidate in candidates:
        src = base_dir / candidate
        if src.exists() and src.is_file():
            return src
    return None


def copy_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def copy_candidate(
    base_dir: Path,
    candidates: Sequence[str],
    destination: Path,
    warnings: list[str],
    required: bool = False,
) -> bool:
    src = first_existing(base_dir, candidates)
    if src is None:
        if required:
            warnings.append(
                f"missing required file in {base_dir}: expected one of {', '.join(candidates)}"
            )
        return False

    copy_file(src, destination)
    return True


def _generate_plot_from_a3m(a3m_path: Path) -> Optional[Path]:
    """Generate 0.jpg next to a3m_path using plot_msa_v2 (same as workflow_a3m_transcript)."""
    try:
        import sys as _sys
        _pipeline_dir = str(Path(__file__).parent)
        if _pipeline_dir not in _sys.path:
            _sys.path.insert(0, _pipeline_dir)
        from plot_big_msa import plot_msa_v2, d_aa_id, annotate_a3m_file_with_plot_identity
        annotate_a3m_file_with_plot_identity(a3m_path)
        out = a3m_path.with_suffix(".jpg")
        plot_title = "/".join(a3m_path.parent.parts[-3:])
        plot_msa_v2(str(a3m_path), d_aa_id, str(out), plot_title, sort_lines=True, dpi=150)
        return out if out.exists() else None
    except Exception:
        return None


def copy_input_profile_plots(label_dir: Path, destination: Path, warnings: list[str]) -> None:
    query_plot = first_existing(label_dir, ["0.jpg", "MSA2_plot.png"])

    # Fallback: generate 0.jpg from the a3m using plot_msa_v2 (error-recovery case)
    if query_plot is None:
        a3m_src = first_existing(label_dir, ["0_annotated_a3m.a3m", "0.a3m"])
        if a3m_src is not None:
            query_plot = _generate_plot_from_a3m(a3m_src)
            if query_plot is None:
                warnings.append(f"plot generation from a3m failed in {label_dir}")

    event_plot = first_existing(label_dir, ["MSA1_plot.png"])

    if query_plot is not None:
        copy_file(query_plot, destination / "profile_a3m_to_query.png")
    else:
        warnings.append(f"missing query profile plot in {label_dir}")

    if event_plot is not None:
        copy_file(event_plot, destination / "profile_a3m_to_event.png")
    else:
        warnings.append(f"missing event profile plot in {label_dir}")


def copy_side_logo_with_shared_fallback(
    base_dir: Path,
    specific_candidates: Sequence[str],
    shared_candidates: Sequence[str],
    destination: Path,
    label: str,
    warnings: list[str],
    used_shared_sources: set[Path],
) -> bool:
    specific = first_existing(base_dir, specific_candidates)
    if specific is not None:
        copy_file(specific, destination)
        return True

    shared = first_existing(base_dir, shared_candidates)
    if shared is not None and shared not in used_shared_sources:
        copy_file(shared, destination)
        used_shared_sources.add(shared)
        warnings.append(
            f"{label} specific logo missing in {base_dir}; used shared fallback {shared.name}"
        )
        return True

    if shared is not None:
        warnings.append(
            f"{label} specific logo missing in {base_dir}; shared fallback {shared.name} already used elsewhere"
        )
        return False

    warnings.append(f"{label} specific logo missing in {base_dir}")
    return False


def build_msa_input(event_dir: Path, target_dir: Path, gene_default: str, warnings: list[str]) -> None:
    msas_input_dir = event_dir / "msas_input"
    if not msas_input_dir.exists():
        warnings.append(f"missing directory: {msas_input_dir}")
        return

    seen_destinations: set[Path] = set()

    for label_dir in sorted(msas_input_dir.iterdir()):
        if not label_dir.is_dir():
            continue

        info_src = label_dir / "info.txt"
        gene_id, transcript_id = parse_info_file(info_src)

        gene_component = sanitize_component(gene_id, gene_default)
        transcript_component = sanitize_component(transcript_id, label_dir.name)

        destination = target_dir / gene_component / transcript_component
        if destination in seen_destinations:
            destination = target_dir / gene_component / f"{transcript_component}__{label_dir.name}"
        seen_destinations.add(destination)
        destination.mkdir(parents=True, exist_ok=True)

        copy_candidate(
            label_dir,
            ["0_annotated_a3m.a3m", "0.a3m"],
            destination / "msa_annotated.a3m",
            warnings,
            required=True,
        )

        copy_input_profile_plots(label_dir, destination, warnings)

        if info_src.exists():
            copy_file(info_src, destination / "info.txt")
        else:
            (destination / "info.txt").write_text(
                f"GeneID: {gene_id or gene_default}\n"
                f"TranscriptID: {transcript_id or label_dir.name}\n"
                f"SourceLabel: {label_dir.name}\n",
                encoding="utf-8",
            )


def copy_msa_outputs(
    event_dir: Path,
    target_dir: Path,
    gene_default: str,
    warnings: list[str],
) -> None:
    align_root = event_dir / "New_alignement"
    source_dir = align_root / "exclusif_paths"

    seed_dir = target_dir / "seed"
    hmm_dir = seed_dir / "HMM"
    expanded_dir = target_dir / "expanded"
    # Keep trailing underscore to match docs/vignettes/output_structure.md.
    msa_path_dir = expanded_dir / "MSA_path_query_"

    seed_dir.mkdir(parents=True, exist_ok=True)
    hmm_dir.mkdir(parents=True, exist_ok=True)
    expanded_dir.mkdir(parents=True, exist_ok=True)

    if not source_dir.exists():
        warnings.append(f"missing directory: {source_dir}")
    else:
        used_shared_logo_sources: set[Path] = set()

        copy_candidate(source_dir, ["seed_CAN.fasta"], seed_dir / "CAN_seed.fasta", warnings)
        copy_candidate(source_dir, ["seed_ALT.fasta"], seed_dir / "ALT_seed.fasta", warnings)

        copy_side_logo_with_shared_fallback(
            source_dir,
            ["CAN_seed_logo.png", "can_seed_logo.png", "cassette_seed.png"],
            ["Combined_plot_of_seed_thoraxe.png"],
            seed_dir / "CAN_seed_logo.png",
            "CAN_seed_logo.png",
            warnings,
            used_shared_logo_sources,
        )
        copy_side_logo_with_shared_fallback(
            source_dir,
            ["ALT_seed_logo.png", "alt_seed_logo.png"],
            ["Combined_plot_of_seed_thoraxe.png"],
            seed_dir / "ALT_seed_logo.png",
            "ALT_seed_logo.png",
            warnings,
            used_shared_logo_sources,
        )

        copy_candidate(
            source_dir,
            ["CAN_seed.hmm", "can_seed_hmmer.hmm", "can_event.hmm", "eventhmmer.hmm", "seed_unified_aligned.hmm"],
            hmm_dir / "CAN_seed.hmm",
            warnings,
        )
        copy_candidate(
            source_dir,
            ["ALT_seed.hmm", "alt_seed_hmmer.hmm", "alt_event.hmm"],
            hmm_dir / "ALT_seed.hmm",
            warnings,
        )

        copy_candidate(source_dir, ["can_ali.fasta"], expanded_dir / "CAN_expanded.fasta", warnings)
        copy_candidate(source_dir, ["alt_ali.fasta"], expanded_dir / "ALT_expanded.fasta", warnings)

        copy_side_logo_with_shared_fallback(
            source_dir,
            ["CAN_expanded_logo.png", "can_expanded_logo.png", "cassette_full.png"],
            ["Combined_plot_after_after_a3m_data.png"],
            expanded_dir / "CAN_expanded_logo.png",
            "CAN_expanded_logo.png",
            warnings,
            used_shared_logo_sources,
        )
        copy_side_logo_with_shared_fallback(
            source_dir,
            ["ALT_expanded_logo.png", "alt_expanded_logo.png"],
            ["Combined_plot_after_after_a3m_data.png"],
            expanded_dir / "ALT_expanded_logo.png",
            "ALT_expanded_logo.png",
            warnings,
            used_shared_logo_sources,
        )

    if not align_root.exists():
        warnings.append(f"missing directory: {align_root}")
        return

    copied_s_exons = 0
    for transcript_dir in sorted(align_root.iterdir()):
        if not transcript_dir.is_dir() or transcript_dir.name == "exclusif_paths":
            continue

        source_transcript_dir = transcript_dir / "exons_msa_increased"
        if not source_transcript_dir.exists():
            source_transcript_dir = transcript_dir

        fasta_files = [
            path
            for path in sorted(source_transcript_dir.glob("msa_s_exon_*.fasta"))
            if "no_filtered" not in path.name.lower() and "non_taken" not in path.name.lower()
        ]

        if not fasta_files:
            continue

        transcript_component = sanitize_component(transcript_dir.name, transcript_dir.name)
        destination_transcript_dir = (
            msa_path_dir / sanitize_component(gene_default, gene_default) / transcript_component
        )
        destination_transcript_dir.mkdir(parents=True, exist_ok=True)

        for src in fasta_files:
            base_name = src.stem
            if base_name.startswith("msa_"):
                base_name = base_name[4:]
            dest_name = f"{base_name}_expanded.fasta"
            copy_file(src, destination_transcript_dir / dest_name)
            copied_s_exons += 1

    if copied_s_exons == 0:
        warnings.append(f"no s-exon expanded files copied from {align_root}")


def choose_phylogeny_source(event_dir: Path) -> Optional[Path]:
    for candidate_name in ("date_a3m", "date_thoraxe"):
        candidate = event_dir / candidate_name
        if not candidate.exists():
            continue
        markers = [
            candidate / "species_to_ott.csv",
            candidate / "date.txt",
            candidate / "final_tree.nwk",
            candidate / "final_tree_pastml" / "named.tree_final_tree.nwk",
            candidate / "annotated_tree.svg",
            candidate / "annotated_tree.png",
        ]
        if any(marker.exists() for marker in markers):
            return candidate
    return None


def try_render_tree_svg(newick_file: Path, output_svg: Path) -> tuple[bool, Optional[str]]:
    try:
        from ete3 import Tree, TreeStyle
    except Exception as exc:  # pragma: no cover
        return False, f"ete3 import failed: {exc}"

    try:
        tree = Tree(str(newick_file), format=1)
        style = TreeStyle()
        style.show_leaf_name = True
        style.show_scale = True
        tree.render(str(output_svg), tree_style=style, units="px", w=1600)
        return True, None
    except Exception as exc:  # pragma: no cover
        return False, str(exc)


def build_phylogeny(event_dir: Path, target_dir: Path, warnings: list[str]) -> None:
    phylogeny_warnings: list[str] = []

    def add_phylogeny_warning(message: str) -> None:
        warnings.append(message)
        phylogeny_warnings.append(message)

    source_dir = choose_phylogeny_source(event_dir)
    if source_dir is None:
        add_phylogeny_warning(f"no phylogeny source found under {event_dir}")
        return

    copy_candidate(source_dir, ["species_to_ott.csv"], target_dir / "species_to_ott.csv", warnings)

    tree_src = first_existing(
        source_dir,
        ["final_tree_pastml/named.tree_final_tree.nwk", "final_tree.nwk"],
    )
    if tree_src is not None:
        copy_file(tree_src, target_dir / "tree.nwk")
    else:
        add_phylogeny_warning(f"missing Newick tree in {source_dir}")

    copy_candidate(source_dir, ["date.txt"], target_dir / "dating.txt", warnings)

    if not copy_candidate(source_dir, ["annotated_tree.svg"], target_dir / "tree.svg", warnings):
        tree_nwk = target_dir / "tree.nwk"
        if tree_nwk.exists():
            rendered, render_error = try_render_tree_svg(tree_nwk, target_dir / "tree.svg")
            if not rendered and render_error:
                add_phylogeny_warning(f"tree.svg rendering failed: {render_error}")

    copy_candidate(source_dir, ["annotated_tree.png"], target_dir / "tree.png", warnings)

    info_lines = [
        f"source_directory: {source_dir}",
        "preferred_source_order: date_a3m > date_thoraxe",
    ]
    if phylogeny_warnings:
        info_lines.append("notes:")
        for entry in phylogeny_warnings:
            info_lines.append(f"- {entry}")

    (target_dir / "info.txt").write_text("\n".join(info_lines) + "\n", encoding="utf-8")


def reorganize_outputs(output_base: Path, gene: str, event: str) -> list[str]:
    warnings: list[str] = []

    event_dir = output_base / "Shire" / event
    if not event_dir.exists():
        raise FileNotFoundError(f"event directory not found: {event_dir}")

    shire_dir = output_base / "Shire"
    for child in sorted(shire_dir.iterdir()):
        if child.is_dir() and child.name != event:
            shutil.rmtree(child)

    msa_input_target = event_dir / "MSA_input"
    msa_output_target = event_dir / "MSA_output"
    phylogeny_target = event_dir / "phylogeny"

    ensure_clean_dir(msa_input_target)
    ensure_clean_dir(msa_output_target)
    ensure_clean_dir(phylogeny_target)

    build_msa_input(event_dir, msa_input_target, gene, warnings)
    copy_msa_outputs(event_dir, msa_output_target, gene, warnings)
    build_phylogeny(event_dir, phylogeny_target, warnings)

    keep = {msa_input_target, msa_output_target, phylogeny_target, event_dir / "ases.txt"}
    for child in sorted(event_dir.iterdir()):
        if child not in keep:
            shutil.rmtree(child) if child.is_dir() else child.unlink()

    return warnings


def build_msa_input_only(output_base: Path, gene: str, event: str) -> list[str]:
    warnings: list[str] = []
    event_dir = output_base / "Shire" / event
    if not event_dir.exists():
        raise FileNotFoundError(f"event directory not found: {event_dir}")
    msa_input_target = event_dir / "MSA_input"
    ensure_clean_dir(msa_input_target)
    build_msa_input(event_dir, msa_input_target, gene, warnings)
    return warnings


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Reorganize Shire outputs to the vignette layout.")
    parser.add_argument("--gene", required=True, help="Gene identifier (e.g. ENSG...).")
    parser.add_argument("--event", required=True, help="Event identifier.")
    parser.add_argument(
        "--output_base",
        required=True,
        type=Path,
        help="Path to the gene directory passed as --output_base in Nextflow.",
    )
    parser.add_argument(
        "--msa-input-only",
        action="store_true",
        help="Only build MSA_input/ from msas_input/ (used on error recovery).",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    if args.msa_input_only:
        try:
            warnings = build_msa_input_only(args.output_base, args.gene, args.event)
        except FileNotFoundError as exc:
            print(f"[ERROR] {exc}", file=sys.stderr)
            return 2
        print(f"[INFO] MSA_input built for {args.gene}/{args.event}")
        if warnings:
            print(f"[WARN] {len(warnings)} warning(s):")
            for warning in warnings:
                print(f"  - {warning}")
        return 0

    try:
        warnings = reorganize_outputs(args.output_base, args.gene, args.event)
    except FileNotFoundError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2
    except Exception as exc:  # pragma: no cover
        print(f"[ERROR] Unexpected failure during output reorganization: {exc}", file=sys.stderr)
        return 1

    print(f"[INFO] Reorganization completed for {args.gene}/{args.event}")
    if warnings:
        print(f"[WARN] {len(warnings)} warning(s):")
        for warning in warnings:
            print(f"  - {warning}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
