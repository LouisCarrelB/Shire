#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
from pathlib import Path
from typing import Optional, Sequence

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")



def sanitize_component(value: Optional[str], fallback: str, max_len: int = 200) -> str:
    raw = (value or "").strip() or fallback
    safe = raw.replace("/", "_").replace("\\", "_")
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", safe)
    safe = safe.strip("._")
    safe = safe[:max_len] if len(safe) > max_len else safe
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


def build_msa_input(event_dir: Path, target_dir: Path, gene_default: str, warnings: list[str], mode: str = "c") -> None:
    msas_input_dir = event_dir / "msas_input"
    if not msas_input_dir.exists():
        warnings.append(f"missing directory: {msas_input_dir}")
        return

    lmap = _label_map(mode)

    for label_dir in sorted(msas_input_dir.iterdir()):
        if not label_dir.is_dir():
            continue

        info_src = label_dir / "info.txt"
        gene_id, transcript_id = parse_info_file(info_src)

        mapped_name = lmap.get(label_dir.name, label_dir.name)
        destination = target_dir / mapped_name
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


def _parse_ases_transcripts(
    event_dir: Path,
) -> tuple[Optional[str], Optional[str], list, list, list, list]:
    """Parse ases.txt → (can_transcript_id, alt_transcript_id, can_exons, alt_exons,
    can_full_path, alt_full_path).

    can_exons/alt_exons: exclusive event s_exons (from "CAN :" / "ALT :" lines).
    can_full_path/alt_full_path: all s_exons in the path (from "CanonicalPath:" /
    "AlternativePath:" lines), excluding start/stop sentinels.
    """
    ases_txt = event_dir / "ases.txt"
    if not ases_txt.exists():
        return None, None, [], [], [], []
    can_id = alt_id = None
    can_exons: list = []
    alt_exons: list = []
    can_full_path: list = []
    alt_full_path: list = []
    for line in ases_txt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("transcritID_CAN :"):
            can_id = line.split(":", 1)[1].strip()
        elif line.startswith("transcritID_ALT :"):
            alt_id = line.split(":", 1)[1].strip()
        elif line.startswith("CAN :"):
            raw = line.split(":", 1)[1].strip()
            can_exons = [e for e in raw.split("/") if e not in ("start", "stop")]
        elif line.startswith("ALT :"):
            raw = line.split(":", 1)[1].strip()
            alt_exons = [e for e in raw.split("/") if e not in ("start", "stop")]
        elif line.startswith("CanonicalPath:"):
            raw = line.split(":", 1)[1].strip()
            can_full_path = [e for e in raw.split("/") if e not in ("start", "stop")]
        elif line.startswith("AlternativePath:"):
            raw = line.split(":", 1)[1].strip()
            alt_full_path = [e for e in raw.split("/") if e not in ("start", "stop")]
    return can_id, alt_id, can_exons, alt_exons, can_full_path, alt_full_path


def _transcript_dir_label(transcript_id: str) -> str:
    """Replicate the directory-name logic from Alignement_ESG.py."""
    tid = transcript_id[:100] if len(transcript_id) > 100 else transcript_id
    return tid.replace("/", "_")


def _label_map(mode: str) -> dict[str, str]:
    if mode == "c":
        return {"can": "presence", "alt": "absence"}
    return {"can": "can", "alt": "alt"}


def copy_msa_outputs(
    event_dir: Path,
    target_dir: Path,
    gene_default: str,
    warnings: list[str],
    all_path: bool = False,
    mode: str = "c",
) -> None:
    lmap = _label_map(mode)
    pres = lmap["can"].upper()
    abse = lmap["alt"].upper()
    align_root = event_dir / "New_alignement"
    source_dir = align_root / "exclusif_paths"

    seed_dir = target_dir / "seed"
    hmm_dir = seed_dir / "HMM"
    seed_msa_path_dir = seed_dir / "MSA_path_query"
    expanded_dir = target_dir / "expanded"
    msa_path_dir = expanded_dir / "MSA_path_query"
    raw_msa_path_dir = msa_path_dir / "raw"

    seed_dir.mkdir(parents=True, exist_ok=True)
    hmm_dir.mkdir(parents=True, exist_ok=True)
    expanded_dir.mkdir(parents=True, exist_ok=True)

    can_transcript_id, alt_transcript_id, can_exons, alt_exons, can_full_path, alt_full_path = _parse_ases_transcripts(event_dir)
    can_label = _transcript_dir_label(can_transcript_id) if can_transcript_id else None
    alt_label = _transcript_dir_label(alt_transcript_id) if alt_transcript_id else None

    if not source_dir.exists():
        warnings.append(f"missing directory: {source_dir}")
    else:
        copy_candidate(source_dir, ["seed_CAN.fasta"], seed_dir / f"{pres}_seed.fasta", warnings)
        copy_candidate(source_dir, ["seed_ALT.fasta"], seed_dir / f"{abse}_seed.fasta", warnings)

        copy_candidate(
            source_dir,
            ["CAN_seed_logo.png", "can_seed_logo.png", "cassette_seed.png"],
            seed_dir / f"{pres}_seed_logo.png",
            warnings,
        )
        copy_candidate(
            source_dir,
            ["ALT_seed_logo.png", "alt_seed_logo.png"],
            seed_dir / f"{abse}_seed_logo.png",
            warnings,
        )

        # seed distribution matrices (logo data); seed KL vector (mut_exclusive only)
        for cand, dst in (("CAN_seed_distribution.csv", f"{pres}_seed_distribution.csv"),
                          ("ALT_seed_distribution.csv", f"{abse}_seed_distribution.csv")):
            src = first_existing(source_dir, [cand])
            if src:
                copy_file(src, seed_dir / dst)
        if mode == "m":
            kl = first_existing(source_dir, ["seed_KL.csv"])
            if kl:
                copy_file(kl, seed_dir / "seed_KL.csv")

        # MEX.png: combined CAN+ALT seed plot, only relevant in mutually exclusive mode
        if mode == "m":
            copy_candidate(
                source_dir,
                ["Combined_plot_of_seed_thoraxe.png"],
                seed_dir / "MEX.png",
                warnings,
            )

        copy_candidate(
            source_dir,
            ["CAN_seed.hmm", "can_seed_hmmer.hmm", "can_event.hmm", "eventhmmer.hmm", "seed_unified_aligned.hmm"],
            hmm_dir / f"{pres}_seed.hmm",
            warnings,
        )
        copy_candidate(
            source_dir,
            ["ALT_seed.hmm", "alt_seed_hmmer.hmm", "alt_event.hmm"],
            hmm_dir / f"{abse}_seed.hmm",
            warnings,
        )

        copy_candidate(source_dir, ["can_ali.fasta"], expanded_dir / f"{pres}_expanded.fasta", warnings)
        copy_candidate(source_dir, ["alt_ali.fasta"], expanded_dir / f"{abse}_expanded.fasta", warnings)

        # raw full alignments → expanded/MSA_path_query/raw/
        # cassette: can_no_filtered.fasta ; mut_exclusive: can_ali_no_filtered.fasta
        can_raw = first_existing(source_dir, ["can_no_filtered.fasta", "can_ali_no_filtered.fasta"])
        alt_raw = first_existing(source_dir, ["alt_no_filtered.fasta", "alt_ali_no_filtered.fasta"])
        # mut_exclusive only: sequences the softmax could not assign to CAN or ALT
        undecided_raw = first_existing(source_dir, ["undecided.fasta"])
        if can_raw or alt_raw or undecided_raw:
            raw_msa_path_dir.mkdir(parents=True, exist_ok=True)
            if can_raw:
                copy_file(can_raw, raw_msa_path_dir / f"{pres}_raw.fasta")
            if alt_raw:
                copy_file(alt_raw, raw_msa_path_dir / f"{abse}_raw.fasta")
            if undecided_raw:
                copy_file(undecided_raw, raw_msa_path_dir / "undecided.fasta")

        copy_candidate(
            source_dir,
            ["CAN_expanded_logo.png", "can_expanded_logo.png", "cassette_full.png"],
            expanded_dir / f"{pres}_expanded_logo.png",
            warnings,
        )
        copy_candidate(
            source_dir,
            ["ALT_expanded_logo.png", "alt_expanded_logo.png"],
            expanded_dir / f"{abse}_expanded_logo.png",
            warnings,
        )

        # combined expanded plot: CAN+ALT expanded logos + reused seed KL bars
        exp_combined = first_existing(source_dir, ["expanded_combined.png"])
        if exp_combined:
            copy_file(exp_combined, expanded_dir / "expanded_combined.png")

    if not align_root.exists():
        warnings.append(f"missing directory: {align_root}")
        return

    # seed/MSA_path_query: donor/acceptor seeds from concatenated_*_after_ali.fasta (always);
    # event s_exon thoraxe seeds only in all_path mode
    output_base = event_dir.parent.parent
    thoraxe_msa_dir = output_base / "thoraxe" / "msa"

    donor_copied = False
    acceptor_copied = False

    flank_lines: list = []
    copied_s_exons = 0
    for transcript_dir in sorted(align_root.iterdir()):
        if not transcript_dir.is_dir() or transcript_dir.name == "exclusif_paths":
            continue

        source_transcript_dir = transcript_dir / "exons_msa_increased"
        if not source_transcript_dir.exists():
            source_transcript_dir = transcript_dir

        all_fasta = [
            path
            for path in sorted(source_transcript_dir.glob("msa_s_exon_*.fasta"))
            if "non_taken" not in path.name.lower()
        ]

        if not all_fasta:
            continue

        dirname = transcript_dir.name
        if can_label and dirname == can_label:
            subdir = lmap["can"]
            form_label, transcript_id = "CAN", can_transcript_id
        elif alt_label and dirname == alt_label:
            subdir = lmap["alt"]
            form_label, transcript_id = "ALT", alt_transcript_id
        else:
            subdir = sanitize_component(dirname, dirname)
            form_label, transcript_id = subdir, dirname

        # seed/MSA_path_query/<form>/: donor + acceptor of THIS form, per transcript.
        # (Previously copied once into lmap["can"] -> the alt form never got its seed
        #  donor/acceptor; only visible in mut_exclusive, which has two transcript dirs.)
        for src_name, dst_name in (("concatenated_donor_after_ali.fasta", "donor.fasta"),
                                   ("concatenated_acceptor_after_ali.fasta", "acceptor.fasta")):
            src = transcript_dir / src_name
            if src.exists():
                dest_dir = seed_msa_path_dir / subdir
                dest_dir.mkdir(parents=True, exist_ok=True)
                copy_file(src, dest_dir / dst_name)
                if dst_name == "donor.fasta":
                    donor_copied = True
                else:
                    acceptor_copied = True

        # collect this form's seed-flank info (written by cut_concatenated_fasta) -> MSA_output/info.txt
        flank_file = transcript_dir / "flank_info.txt"
        if flank_file.exists():
            info = {}
            for line in flank_file.read_text().splitlines():
                if "\t" in line:
                    k, v = line.split("\t", 1)
                    info[k.strip()] = v.strip()
            try:
                exon_len = int(info.get("exon_len", "0"))
                la = int(info.get("left_added", "0"))
                ra = int(info.get("right_added", "0"))
                flank_lines.append(
                    f"{form_label} ({transcript_id}): exon {exon_len} aa, "
                    f"left +{la}, right +{ra}  -> seed {exon_len + la + ra} aa"
                )
            except ValueError:
                pass

        # expanded/MSA_path_query: donor + acceptor always; other s_exons only in all_path mode
        filtered_fasta = [p for p in all_fasta if "no_filtered" not in p.name.lower()]
        donor_acceptor = [p for p in filtered_fasta if p.stem in ("msa_s_exon_donor", "msa_s_exon_acceptor")]
        other_s_exons = [p for p in filtered_fasta if p.stem not in ("msa_s_exon_donor", "msa_s_exon_acceptor")] if all_path else []
        to_copy = donor_acceptor + other_s_exons
        # _no_filtered files exist only in all_path_and_filter mode → copy as _raw
        raw_s_exons = [p for p in all_fasta if "no_filtered" in p.name.lower()] if all_path else []
        if to_copy or raw_s_exons:
            dest_expanded = msa_path_dir / subdir
            dest_expanded.mkdir(parents=True, exist_ok=True)
            for src in to_copy:
                base_name = src.stem
                if base_name.startswith("msa_"):
                    base_name = base_name[4:]
                copy_file(src, dest_expanded / f"{base_name}_expanded.fasta")
                copied_s_exons += 1
            for src in raw_s_exons:
                base_name = src.stem.replace("_no_filtered", "")
                if base_name.startswith("msa_"):
                    base_name = base_name[4:]
                copy_file(src, dest_expanded / f"{base_name}_raw.fasta")
                copied_s_exons += 1

        # seed/HMM/can|alt/: donor, acceptor, and per-s-exon HMMs from transcript dir root
        hmm_subdir = hmm_dir / subdir
        for hmm_src, hmm_name in [
            (transcript_dir / "hmm_donor.hmm", "donor.hmm"),
            (transcript_dir / "hmm_acceptor.hmm", "acceptor.hmm"),
        ]:
            if hmm_src.exists():
                hmm_subdir.mkdir(parents=True, exist_ok=True)
                copy_file(hmm_src, hmm_subdir / hmm_name)
        for hmm_src in sorted(transcript_dir.glob("msa_s_exon_*.hmm")):
            base_name = hmm_src.stem
            if base_name.startswith("msa_"):
                base_name = base_name[4:]
            hmm_subdir.mkdir(parents=True, exist_ok=True)
            copy_file(hmm_src, hmm_subdir / f"{base_name}.hmm")

    if not donor_copied:
        warnings.append(f"concatenated_donor_after_ali.fasta not found in any transcript dir under {align_root}")
    if not acceptor_copied:
        warnings.append(f"concatenated_acceptor_after_ali.fasta not found in any transcript dir under {align_root}")

    # MSA_output/info.txt: how many residues were added around each form's differential exon
    if flank_lines:
        with open(target_dir / "info.txt", "w") as fh:
            fh.write("Event seed: flanking residues added around the differential exon "
                     "(target 3 aa per side, capped at the protein start/stop boundaries).\n")
            for line in flank_lines:
                fh.write(line + "\n")

    if all_path and thoraxe_msa_dir.exists():
        for path_type, exon_list in [(lmap["can"], can_exons), (lmap["alt"], alt_exons)]:
            if not exon_list:
                continue
            dest = seed_msa_path_dir / path_type
            dest.mkdir(parents=True, exist_ok=True)
            for exon_id in exon_list:
                src = thoraxe_msa_dir / f"msa_s_exon_{exon_id}.fasta"
                if src.exists():
                    copy_file(src, dest / f"s_exon_{exon_id}.fasta")

    if copied_s_exons == 0:
        warnings.append(f"no s-exon expanded files copied from {align_root}")


def choose_phylogeny_source(event_dir: Path) -> Optional[Path]:
    for candidate_name in ("date_a3m",):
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


def try_render_schema_svg(phylo_dir: Path, mode: str = "c") -> tuple[bool, Optional[str]]:
    """Génère phylo_dir/tree_schema.svg (schéma simplifié collapsé aux classes
    cibles) via make_simple_trees_asis (mode asis, réutilise les états, pas de
    pastml). Nécessite tree.nwk + species_to_ott.csv + dating.txt déjà présents
    dans phylo_dir. C'est le SVG par défaut (le full tree n'est produit que si
    --render-full-tree)."""
    try:
        import make_simple_trees_asis as mst
    except Exception as exc:  # pragma: no cover
        return False, f"import make_simple_trees_asis failed: {exc}"
    try:
        mst.SAME_LENGTH = False
    except Exception:
        pass
    try:
        match = re.search(r"ENSG\d+", str(phylo_dir))
        label = match.group(0) if match else phylo_dir.name
        event_id = phylo_dir.parent.name if phylo_dir.parent is not None else ""
        # Mode m (mutuellement exclusif) -> legende CAN/ALT/BOTH ; sinon cassette
        # (Presence/Absence/Potentially spliced).
        labels = {"CAN": "CAN", "ALT": "ALT", "BOTH": "BOTH"} if mode == "m" else None
        ok = mst.render_schema_svg(
            str(phylo_dir / "tree.nwk"), str(phylo_dir), label=label, event_id=event_id,
            svg_name="tree_schema.svg", svg_named_name="tree_schema_named.svg", labels=labels)
        if not ok:
            return False, "no TARGET_CLASS in tree (schema empty)"
        return True, None
    except Exception as exc:  # pragma: no cover
        return False, str(exc)


def build_phylogeny(event_dir: Path, target_dir: Path, warnings: list[str], mode: str = "c") -> None:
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

    # copy_candidate n'avertit QUE si required=True : sans ca, un event qui a un arbre
    # mais pas de date sortait sans le moindre signal. C'est ainsi que 3 events du run
    # des 2 611 ont ete ranges proprement, avec phylogeny/ et sans dating.txt, et que
    # personne ne l'a vu. On arme le controle et on le persiste dans le dossier de
    # l'event : date_by_two_msa.py sort en 0 meme quand il ne date rien, donc aucun
    # code de retour ne peut le detecter en amont.
    if not copy_candidate(source_dir, ["date.txt"], target_dir / "dating.txt",
                          warnings, required=True):
        add_phylogeny_warning(
            f"missing date.txt in {source_dir}: the event has a tree but no dating")
        try:
            (event_dir / "dating_error.txt").write_text(
                f"[reorganize_outputs] missing date.txt in {source_dir}\n"
                "date_by_two_msa.py produced a tree but no dating: the event cannot be dated.\n",
                encoding="utf-8")
        except OSError as exc:
            warnings.append(f"dating_error.txt not written: {exc}")

    # SVG. Par défaut : SCHÉMA simplifié (tree_schema.svg) via make_simple_trees_asis.
    # Le full tree annoté (tree.svg) n'est copié que si --render-full-tree a été
    # passé en amont (=> annotated_tree.svg existe). Plus de rendu full "moche" par
    # défaut ; sauf demande explicite du full tree.
    annotated_svg = source_dir / "annotated_tree.svg"
    if annotated_svg.exists():
        copy_file(annotated_svg, target_dir / "tree.svg")
    tree_nwk = target_dir / "tree.nwk"
    if tree_nwk.exists():
        ok_schema, schema_error = try_render_schema_svg(target_dir, mode=mode)
        if not ok_schema and schema_error:
            add_phylogeny_warning(f"tree_schema.svg generation failed: {schema_error}")

    copy_candidate(source_dir, ["annotated_tree.png"], target_dir / "tree.png", warnings)

    # PastML output: si présent dans date_a3m/pastML/, on le conserve dans phylogeny/pastML/
    pastml_src = source_dir / "pastML"
    if pastml_src.exists() and pastml_src.is_dir():
        pastml_dst = target_dir / "pastML"
        if pastml_dst.exists():
            shutil.rmtree(pastml_dst)
        shutil.copytree(pastml_src, pastml_dst)



_PA_SUBS = [
    (re.compile(r"Presence=CAN\b"), "Presence=PRESENCE"),
    (re.compile(r"Presence=ALT\b"), "Presence=ABSENCE"),
    (re.compile(r"status=CAN\b"), "status=PRESENCE"),
    (re.compile(r"status=ALT\b"), "status=ABSENCE"),
    (re.compile(r"\bbit_res_CAN\b"), "bit_res_PRESENCE"),
    (re.compile(r"\bbit_res_ALT\b"), "bit_res_ABSENCE"),
    (re.compile(r"\bbit_CAN\b"), "bit_PRESENCE"),
    (re.compile(r"\bbit_ALT\b"), "bit_ABSENCE"),
    (re.compile(r"\bEvalue_non_hmm_CAN\b"), "Evalue_non_hmm_PRESENCE"),
    (re.compile(r"\bEvalue_non_hmm_ALT\b"), "Evalue_non_hmm_ABSENCE"),
    (re.compile(r"\bEvalue_CAN\b"), "Evalue_PRESENCE"),
    (re.compile(r"\bEvalue_ALT\b"), "Evalue_ABSENCE"),
    (re.compile(r"\balt_label=ALT_"), "absence_label=ABSENCE_"),
    (re.compile(r"\balt_label=ALT\b"), "absence_label=ABSENCE"),
    (re.compile(r"\bALT_([MGX]_[MGX])\b"), r"ABSENCE_\1"),
    (re.compile(r"\btranscritID_CAN\b"), "transcritID_PRESENCE"),
    (re.compile(r"(^|\s)CAN :"), r"\1PRESENCE :"),
    # MSA_output/info.txt lists one line per form: "CAN (ENST.../...): exon 9 aa, ...".
    # Without this the only file left saying CAN in a cassette run was that one.
    (re.compile(r"(?m)^CAN \("), "PRESENCE ("),
    (re.compile(r"(?m)^ALT \("), "ABSENCE ("),
]


def _rewrite_states_presence_absence(event_dir: Path) -> None:
    """Cassette (skipped-exon) uniquement : dans les fichiers FINAUX, réécrit les
    états CAN/ALT en PRESENCE/ABSENCE (BOTH inchangé). Appelée seulement pour
    mode=='c' → MEX garde CAN/ALT. N'agit que sur les sorties finales : toute la
    logique interne du pipeline a déjà consommé les CAN/ALT → aucun impact.
    Substitutions ciblées par champ (pas de remplacement aveugle)."""
    def _rewrite_text(p: Path) -> None:
        if not p.is_file():
            return
        try:
            t = p.read_text(encoding="utf-8")
        except Exception:
            return
        new = t
        for rx, rep in _PA_SUBS:
            new = rx.sub(rep, new)
        if new != t:
            p.write_text(new, encoding="utf-8")

    _rewrite_text(event_dir / "ases.txt")
    _rewrite_text(event_dir / "phylogeny" / "tree.nwk")
    _rewrite_text(event_dir / "phylogeny" / "dating.txt")
    msa_in = event_dir / "MSA_input"
    if msa_in.exists():
        for f in msa_in.rglob("*.a3m"):
            _rewrite_text(f)
    msa_out = event_dir / "MSA_output"
    if msa_out.exists():
        for f in msa_out.rglob("*.fasta"):
            _rewrite_text(f)
        _rewrite_text(msa_out / "info.txt")

    # species_to_ott.csv (TSV) : valeurs de la colonne Presence + en-têtes GeneIDs
    sp = event_dir / "phylogeny" / "species_to_ott.csv"
    if sp.is_file():
        try:
            lines = sp.read_text(encoding="utf-8").splitlines()
        except Exception:
            lines = []
        if lines:
            header = ["GeneIDs_PRESENCE" if h == "GeneIDs_CAN"
                      else "GeneIDs_ABSENCE" if h == "GeneIDs_ALT" else h
                      for h in lines[0].split("\t")]
            pres_i = header.index("Presence") if "Presence" in header else None
            vmap = {"CAN": "PRESENCE", "ALT": "ABSENCE"}
            out = ["\t".join(header)]
            for ln in lines[1:]:
                if pres_i is not None:
                    cols = ln.split("\t")
                    if len(cols) > pres_i:
                        cols[pres_i] = vmap.get(cols[pres_i], cols[pres_i])
                    out.append("\t".join(cols))
                else:
                    out.append(ln)
            sp.write_text("\n".join(out) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# parameters.txt — what the run was actually given
#
# Same layout in both modes, so two events can be compared line by line. The
# only difference is the mode-specific section: how absences are called for a
# cassette exon, how homologues are assigned to a form for mutually exclusive
# exons. A cassette run has no vote, so it carries no vote section rather than
# a section full of "not applicable".
# ---------------------------------------------------------------------------

_FORM_FOLDERS = {"c": [("presence", "PRESENCE")],
                 "m": [("can", "CAN"), ("alt", "ALT")]}

_FLAG_WIDTH = 25

_DELETION_LEVELS = {
    "0": "every sequence lacking the exon",
    "1": "all but the sequences matching neither flanking s-exon",
    "2": "sequences anchored on both flanking s-exons",
}


def _format_value(value) -> str:
    if value is None or value == "" or value is False:
        return "not set"
    if value is True:
        return "yes"
    return str(value)


def _line(flag: str, value, comment: str = "") -> str:
    rendered = _format_value(value)
    if not comment:
        return f"  {flag:<{_FLAG_WIDTH}}{rendered}"
    return f"  {flag:<{_FLAG_WIDTH}}{rendered:<8}  {comment}"


def _read_query_info(msa_input_dir: Path, folder: str) -> str:
    info = msa_input_dir / folder / "info.txt"
    if not info.is_file():
        return "not recorded"
    fields = {}
    for raw in info.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ":" in raw:
            key, value = raw.split(":", 1)
            fields[key.strip()] = value.strip()
    joined = " ".join(x for x in (fields.get("GeneID", ""), fields.get("TranscriptID", "")) if x)
    return joined or "not recorded"


def _msa_source(settings: dict) -> str:
    if settings.get("msa_input_path"):
        return f"gene-family alignment, --msa_input_path {settings['msa_input_path']}"
    given = [f"--msa_{label} {settings[f'msa_{label}']}"
             for label in ("can", "alt") if settings.get(f"msa_{label}")]
    if given:
        return "; ".join(given)
    return f"already staged in the event folder (--start_from {settings.get('start_from', 'align')})"


def render_parameters(gene: str, event: str, mode: str, settings: dict,
                      msa_input_dir: Path) -> str:
    lines = [
        f"Shire {settings.get('shire_version', 'unknown')}",
        f"Gene: {gene}",
        f"Event: {event}",
        "Mode: " + ("m (mutually exclusive exons)" if mode == "m" else "c (cassette exon)"),
        "",
        "Input",
        f"  {'MSA source':<{_FLAG_WIDTH}}{_msa_source(settings)}",
    ]
    for folder, label in _FORM_FOLDERS.get(mode, _FORM_FOLDERS["c"]):
        lines.append(f"  {label + ' query':<{_FLAG_WIDTH}}{_read_query_info(msa_input_dir, folder)}")

    path_mode = ("all canonical s-exons, HMM-filtered" if settings.get("all_path_and_filter")
                 else "all canonical s-exons" if settings.get("all_path")
                 else "donor and acceptor only")
    lines += [
        "",
        "Homologue filtering",
        _line("--filter_evalue", settings.get("filter_evalue")),
        _line("--filter_bit", settings.get("filter_bit")),
        _line("--filter_bit_res", settings.get("filter_bit_res")),
        f"  {'s-exons aligned':<{_FLAG_WIDTH}}{path_mode}",
    ]

    if mode == "m":
        assign = settings.get("assign") or "vote"
        lines += ["", "Form assignment", _line("--assign", assign)]
        if assign == "vote":
            lines += [
                _line("--vote_kl_thr", settings.get("vote_kl_thr"),
                      "minimum KL weight for a column to vote"),
                _line("--vote_floor", settings.get("vote_floor"),
                      "minimum residue frequency to read a column"),
                _line("--vote_mincov", settings.get("vote_mincov"),
                      "fraction of the voting columns a sequence must read"),
                _line("--vote_min_agree", settings.get("vote_min_agree"),
                      "vote margin, absolute floor"),
                _line("--vote_agree_frac", settings.get("vote_agree_frac"),
                      "vote margin, fraction of the voting columns"),
            ]
        else:
            lines.append(_line("--treshold_softmax", settings.get("treshold_softmax")))
    else:
        level = str(settings.get("lvl_filter_del", ""))
        lines += [
            "",
            "Absence calling",
            _line("--lvl_filter_del", level, _DELETION_LEVELS.get(level, "")),
        ]

    lines += [
        "",
        "Dating",
        _line("--reconstruction_method", settings.get("reconstruction_method")),
        _line("--timetree_dir", settings.get("timetree_dir")),
        _line("--ott_dir", settings.get("ott_dir")),
        "",
    ]
    return "\n".join(lines)


def write_parameters(event_dir: Path, gene: str, event: str, mode: str,
                     settings: dict, warnings: list) -> None:
    if not settings:
        warnings.append("parameters.txt not written: no run parameters supplied")
        return
    try:
        text = render_parameters(gene, event, mode, settings, event_dir / "MSA_input")
        (event_dir / "parameters.txt").write_text(text, encoding="utf-8")
    except Exception as exc:
        warnings.append(f"parameters.txt not written: {exc}")


def reorganize_outputs(output_base: Path, gene: str, event: str, all_path: bool = False,
                       mode: str = "c", settings: dict = None) -> list[str]:
    warnings: list[str] = []

    event_dir = output_base / "Shire" / event
    if not event_dir.exists():
        raise FileNotFoundError(f"event directory not found: {event_dir}")

    # Cas erreur : si error.txt (ou Omic_MSA_error.txt) existe, on ne garde que
    # ases.txt + le(s) fichier(s) d'erreur, on supprime tout le reste.
    error_files = [event_dir / "error.txt", event_dir / "Omic_MSA_error.txt"]
    has_error = any(f.exists() for f in error_files)
    if has_error:
        write_parameters(event_dir, gene, event, mode, settings or {}, warnings)
        keep = {event_dir / "ases.txt", event_dir / "parameters.txt", event_dir / "status.txt",
                *(f for f in error_files if f.exists())}
        for child in sorted(event_dir.iterdir()):
            if child not in keep:
                shutil.rmtree(child) if child.is_dir() else child.unlink()
        return warnings

    msa_input_target = event_dir / "MSA_input"
    msa_output_target = event_dir / "MSA_output"
    phylogeny_target = event_dir / "phylogeny"

    ensure_clean_dir(msa_input_target)
    ensure_clean_dir(msa_output_target)
    ensure_clean_dir(phylogeny_target)

    build_msa_input(event_dir, msa_input_target, gene, warnings, mode=mode)
    copy_msa_outputs(event_dir, msa_output_target, gene, warnings, all_path=all_path, mode=mode)
    build_phylogeny(event_dir, phylogeny_target, warnings, mode=mode)

    # Cassette (skipped-exon) : CAN/ALT → PRESENCE/ABSENCE dans les sorties finales
    # (BOTH inchangé). Gated mode=="c" → MEX garde CAN/ALT. Fait ici, après que
    # toute la logique interne a relu les CAN/ALT → aucun impact pipeline ni MEX.
    if mode == "c":
        _rewrite_states_presence_absence(event_dir)

    # Copy candidates_scores.csv to event root before cleanup
    candidates_src = event_dir / "fastas_for_query" / "can" / "candidates_scores.csv"
    candidates_dst = event_dir / "candidates_scores.csv"
    if candidates_src.exists():
        shutil.copy2(candidates_src, candidates_dst)

    # dating_error.txt : DATE_A3M a echoue sans que le pipeline s'arrete. L'event garde
    # son arbre mais n'a pas de date, et sans ce fichier l'absence de dating.txt serait
    # la seule trace -- c'est ainsi que 3 events du run des 2 611 sont passes inapercus.
    # On le preserve et on le remonte dans les avertissements de parameters.txt.
    dating_error = event_dir / "dating_error.txt"
    if dating_error.exists():
        first = dating_error.read_text(encoding="utf-8", errors="replace").strip().splitlines()
        warnings.append("dating failed: " + (first[0] if first else "see dating_error.txt"))

    # parameters.txt is written last: it reads the query description from the
    # MSA_input folder that build_msa_input has just put in place.
    write_parameters(event_dir, gene, event, mode, settings or {}, warnings)

    keep = {msa_input_target, msa_output_target, phylogeny_target,
            event_dir / "ases.txt",
            event_dir / "parameters.txt",
            event_dir / "status.txt",
            event_dir / "candidates_scores.csv",
            dating_error}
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
    parser.add_argument(
        "--all-path",
        action="store_true",
        help="Pipeline was run with --all_path or --all_path_and_filter: copy s_exon MSAs to MSA_path_query.",
    )
    parser.add_argument(
        "--mode",
        choices=["c", "m"],
        default="c",
        help="Event mode: c=cassette, m=mutually exclusive. In mode m, Combined_plot_of_seed_thoraxe.png is copied as MEX.png.",
    )
    parser.add_argument(
        "--params-json",
        type=Path,
        default=None,
        help="JSON file holding the run parameters, rendered as parameters.txt in the event folder.",
    )
    return parser.parse_args()


def load_settings(path: Path) -> dict:
    if path is None:
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        print(f"[WARN] could not read run parameters from {path}: {exc}", file=sys.stderr)
        return {}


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
        warnings = reorganize_outputs(args.output_base, args.gene, args.event,
                                      all_path=args.all_path, mode=args.mode,
                                      settings=load_settings(args.params_json))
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
