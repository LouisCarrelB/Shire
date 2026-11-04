from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path


def _default_pipeline_dir() -> Path:
    return Path(__file__).resolve().parents[2] / "pipeline"


def _bool_to_nf(value: bool) -> str:
    return "true" if value else "false"


def run_pipeline(args: argparse.Namespace) -> int:
    pipeline_dir = args.pipeline_dir.resolve()
    nf_script = pipeline_dir / "Shire_main.nf"
    nf_config = pipeline_dir / "nextflow_shire.config"

    if not nf_script.exists():
        print(f"Missing Nextflow script: {nf_script}", file=sys.stderr)
        return 2
    if not nf_config.exists():
        print(f"Missing Nextflow config: {nf_config}", file=sys.stderr)
        return 2

    base_dir = args.base_dir.resolve() if args.base_dir else pipeline_dir
    output_base = args.output_base.resolve() if args.output_base else (Path.cwd() / "shire_results")

    cmd = [
        "nextflow",
        "run",
        str(nf_script),
        "-c",
        str(nf_config),
        "--subset",
        str(args.subset.resolve()),
        "--table",
        str(args.table.resolve()),
        "--mode",
        args.mode,
        "--base_dir",
        str(base_dir),
        "--output_base",
        str(output_base),
        "--start_from",
        args.start_from,
        "--run_noncritical",
        _bool_to_nf(args.run_noncritical),
    ]

    if args.msa_input_path:
        cmd.extend(["--msa_input_path", str(args.msa_input_path.resolve())])

    if args.filter_evalue is not None:
        cmd.extend(["--filter_evalue", str(args.filter_evalue)])

    # Assignation CAN/ALT du pool (mut_exclusive) : vote (defaut) ou softmax.
    if args.assign is not None:
        cmd.extend(["--assign", str(args.assign)])
    for opt, val in (("--vote_kl_thr", args.vote_kl_thr),
                     ("--vote_floor", args.vote_floor),
                     ("--vote_mincov", args.vote_mincov),
                     ("--vote_min_agree", args.vote_min_agree),
                     ("--vote_agree_frac", args.vote_agree_frac),
                     ):
        if val is not None:
            cmd.extend([opt, str(val)])
    if args.filter_bit is not None:
        cmd.extend(["--filter_bit", str(args.filter_bit)])
    if args.filter_bit_res is not None:
        cmd.extend(["--filter_bit_res", str(args.filter_bit_res)])
    if args.all_path_and_filter:
        cmd.append("--all_path_and_filter")
    elif args.all_path:
        cmd.append("--all_path")
    if args.lvl_filter_del is not None:
        cmd.extend(["--lvl_filter_del", str(args.lvl_filter_del)])

    if args.timetree_dir:
        cmd.extend(["--timetree_dir", str(args.timetree_dir.resolve())])
    if args.reconstruction_method:
        cmd.extend(["--reconstruction_method", args.reconstruction_method])

    if args.profile:
        cmd.extend(["-profile", args.profile])

    if args.resume:
        cmd.append("-resume")

    if args.nextflow_args:
        extra = shlex.split(args.nextflow_args)
        cmd.extend(extra)

    env = os.environ.copy()
    if args.work_dir:
        env["NXF_WORK"] = str(args.work_dir.resolve())

    print("Executing:", " ".join(shlex.quote(part) for part in cmd))
    return subprocess.call(cmd, env=env)


def show_paths(args: argparse.Namespace) -> int:
    pipeline_dir = args.pipeline_dir.resolve()
    print(f"pipeline_dir={pipeline_dir}")
    print(f"nextflow_script={pipeline_dir / 'Shire_main.nf'}")
    print(f"nextflow_config={pipeline_dir / 'nextflow_shire.config'}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Shire CLI for the PROMISE algorithm")
    parser.add_argument(
        "--pipeline-dir",
        type=Path,
        default=_default_pipeline_dir(),
        help="Directory containing Shire_main.nf and companion scripts",
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser("run", help="Run the Shire Nextflow pipeline")
    run_parser.add_argument("--subset", type=Path, required=True, help="Text file with ENSG IDs")
    run_parser.add_argument("--table", type=Path, required=True, help="CSV table with events")
    run_parser.add_argument("--mode", choices=["c", "m"], required=True, help="c=cassette, m=mut_exclusive")
    run_parser.add_argument(
        "--start-from",
        choices=["full", "transcripts", "align", "dates"],
        default="full",
        help="Start stage in the workflow",
    )
    run_parser.add_argument("--output-base", type=Path, default=None, help="Output root directory")
    run_parser.add_argument("--base-dir", type=Path, default=None, help="Script base dir used inside pipeline")
    run_parser.add_argument("--profile", default=None, help="Nextflow profile (e.g. slurm)")
    run_parser.add_argument("--resume", action="store_true", help="Enable Nextflow resume")
    run_parser.add_argument(
        "--msa-input-path",
        type=Path,
        default=None,
        help="Path to input FASTA/A3M (or directory) to convert/use as query alignment input",
    )
    run_parser.add_argument(
        "--no-run-noncritical",
        action="store_true",
        help="Disable non-critical step ANNOTATE_A3M",
    )
    run_parser.add_argument("--work-dir", type=Path, default=None, help="Set NXF_WORK directory")
    run_parser.add_argument(
        "--assign", choices=["vote", "softmax"], default=None,
        help="Assignation CAN/ALT du pool en mut_exclusive (defaut pipeline: vote).",
    )
    run_parser.add_argument("--vote-kl-thr", dest="vote_kl_thr", type=float, default=None,
                            help="Vote : poids KL minimal d'une colonne discriminante.")
    run_parser.add_argument("--vote-floor", dest="vote_floor", type=float, default=None,
                            help="Vote : frequence minimale du residu pour lire une colonne.")
    run_parser.add_argument("--vote-mincov", dest="vote_mincov", type=float, default=None,
                            help="Vote : fraction minimale de D que la sequence doit lire.")
    run_parser.add_argument("--vote-min-agree", dest="vote_min_agree", type=int, default=None,
                            help="Vote : plancher absolu de l'ecart de voix.")
    run_parser.add_argument("--vote-agree-frac", dest="vote_agree_frac", type=float, default=None,
                            help="Vote : part adaptative de l'ecart exige.")
    run_parser.add_argument(
        "--filter-evalue", type=float, default=None,
        help="E-value threshold for alignment filtering (default: 0.01 from config)",
    )
    run_parser.add_argument(
        "--filter-bit", type=float, default=None,
        help="Bitscore threshold for alignment filtering",
    )
    run_parser.add_argument(
        "--filter-bit-res", type=float, default=None,
        help="Per-residue bitscore threshold for alignment filtering",
    )
    run_parser.add_argument(
        "--all-path", action="store_true",
        help="Keep all paths (no filtering)",
    )
    run_parser.add_argument(
        "--all-path-and-filter", action="store_true",
        help="Keep all paths with filtering",
    )
    run_parser.add_argument(
        "--lvl-filter-del", type=int, choices=[0, 1, 2], default=None,
        help="Alt deletion filtering level: 2=M_M only, 1=exclude G_G, 0=all (default: 2 from config)",
    )
    run_parser.add_argument(
        "--timetree-dir",
        type=Path,
        default=None,
        help="Root TimeTree directory (Time_tree/*.nwk + ncbi_taxonomy/names.dmp). Enables hard_dollo/pastml.",
    )
    run_parser.add_argument(
        "--reconstruction-method",
        choices=["sankoff", "hard_dollo", "pastml", "fitch"],
        default=None,
        help="Ancestral reconstruction method (default: sankoff for cassette, fitch for mut_exclusive)",
    )
    run_parser.add_argument(
        "--nextflow-args",
        default="",
        help="Raw extra arguments appended to nextflow command",
    )
    run_parser.set_defaults(func=run_pipeline)

    paths_parser = subparsers.add_parser("paths", help="Show resolved pipeline paths")
    paths_parser.set_defaults(func=show_paths)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "run":
        args.run_noncritical = not args.no_run_noncritical

    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
