"""Command line front end for the Shire Nextflow pipeline.

Two steps, because Shire does not build the homologue alignments:

    shire prepare ...                 pick the query transcript of each form and
                                      write its sequence to
                                      fastas_for_query/<label>/transcript.fasta
    (build one MSA per query)
    shire run ... --msa can=... [--msa alt=...]

`shire run --msa-input-path <gene folder>` is the other way in: a single
gene-family alignment from which the query is identified by best match against
the ThorAxe transcripts.
"""
from __future__ import annotations

import argparse
import csv
import os
import shlex
import subprocess
import sys
from pathlib import Path

VALID_LABELS = ("can", "alt")


def _default_pipeline_dir() -> Path:
    return Path(__file__).resolve().parents[2] / "pipeline"


def _bool_to_nf(value: bool) -> str:
    return "true" if value else "false"


class MsaAction(argparse.Action):
    """--msa can=file / --msa alt=file, repeatable."""

    def __call__(self, parser, namespace, values, option_string=None):
        mapping = getattr(namespace, self.dest, None) or {}
        if "=" not in values:
            parser.error(f"--msa expects <label>=<file>, got {values!r} "
                         f"(labels: {', '.join(VALID_LABELS)})")
        label, path = values.split("=", 1)
        label = label.strip().lower()
        if label not in VALID_LABELS:
            parser.error(f"--msa: unknown label {label!r} (expected {' or '.join(VALID_LABELS)})")
        resolved = Path(path).expanduser()
        if not resolved.is_file():
            parser.error(f"--msa {label}: file not found: {resolved}")
        if label in mapping:
            parser.error(f"--msa {label} given twice")
        mapping[label] = resolved.resolve()
        setattr(namespace, self.dest, mapping)


def build_command(args: argparse.Namespace, pipeline_dir: Path) -> list[str]:
    nf_script = pipeline_dir / "Shire_main.nf"
    nf_config = pipeline_dir / "nextflow_shire.config"

    base_dir = args.base_dir.resolve() if args.base_dir else pipeline_dir
    output_base = args.output_base.resolve() if args.output_base else (Path.cwd() / "shire_results")

    cmd = [
        "nextflow", "run", str(nf_script),
        "-c", str(nf_config),
        "--subset", str(args.subset.resolve()),
        "--table", str(args.table.resolve()),
        "--mode", args.mode,
        "--base_dir", str(base_dir),
        "--output_base", str(output_base),
        "--start_from", args.start_from,
        "--run_noncritical", _bool_to_nf(args.run_noncritical),
    ]

    if args.command == "prepare":
        cmd.extend(["--stop_after", "transcripts"])

    for label, path in sorted((args.msa or {}).items()):
        cmd.extend([f"--msa_{label}", str(path)])

    if args.msa_input_path:
        cmd.extend(["--msa_input_path", str(args.msa_input_path.resolve())])

    if args.filter_evalue is not None:
        cmd.extend(["--filter_evalue", str(args.filter_evalue)])
    if args.filter_bit is not None:
        cmd.extend(["--filter_bit", str(args.filter_bit)])
    if args.filter_bit_res is not None:
        cmd.extend(["--filter_bit_res", str(args.filter_bit_res)])
    if args.lvl_filter_del is not None:
        cmd.extend(["--lvl_filter_del", str(args.lvl_filter_del)])
    if getattr(args, "absence_flancs_adjacents", False):
        cmd.append("--absence_flancs_adjacents")
    if args.all_path_and_filter:
        cmd.append("--all_path_and_filter")
    elif args.all_path:
        cmd.append("--all_path")

    # Assignment of the homologue pool to CAN or ALT (mode m only).
    if args.assign is not None:
        cmd.extend(["--assign", str(args.assign)])
    for option, value in (("--vote_kl_thr", args.vote_kl_thr),
                          ("--vote_floor", args.vote_floor),
                          ("--vote_mincov", args.vote_mincov),
                          ("--vote_min_agree", args.vote_min_agree),
                          ("--vote_agree_frac", args.vote_agree_frac)):
        if value is not None:
            cmd.extend([option, str(value)])

    if args.timetree_dir:
        cmd.extend(["--timetree_dir", str(args.timetree_dir.resolve())])
    if args.ott_dir:
        cmd.extend(["--ott_dir", str(args.ott_dir.resolve())])
    if args.reconstruction_method:
        cmd.extend(["--reconstruction_method", args.reconstruction_method])

    if args.profile:
        cmd.extend(["-profile", args.profile])
    if args.resume:
        cmd.append("-resume")
    if args.nextflow_args:
        cmd.extend(shlex.split(args.nextflow_args))

    return cmd


def run_pipeline(args: argparse.Namespace) -> int:
    pipeline_dir = args.pipeline_dir.resolve()
    for required in ("Shire_main.nf", "nextflow_shire.config"):
        if not (pipeline_dir / required).exists():
            print(f"{required} not found in {pipeline_dir}.\n"
                  f"The Nextflow scripts live in the repository, next to this package: "
                  f"install with `pip install -e .` from a clone, or point at them "
                  f"with --pipeline-dir.", file=sys.stderr)
            return 2

    cmd = build_command(args, pipeline_dir)

    env = os.environ.copy()
    if args.work_dir:
        env["NXF_WORK"] = str(args.work_dir.resolve())

    print("Executing:", " ".join(shlex.quote(part) for part in cmd))
    if args.command == "run" and args.output_base:
        for event in event_ids(args.subset, args.table, args.output_base.resolve()):
            # A verdict from a previous run must not outlive it. A stale error.txt is
            # worse: reorganize_outputs keeps it and deletes everything else, so a
            # successful rerun would be wiped by the previous failure.
            folder = args.output_base.resolve() / "Shire" / event
            for name in ("status.txt", "error.txt"):
                (folder / name).unlink(missing_ok=True)

    code = subprocess.call(cmd, env=env)
    if args.command == "run" and args.output_base:
        report_status(args.subset, args.table, args.output_base.resolve())
    return code


def event_ids(subset: Path, table: Path, output_base: Path) -> list[str]:
    """Events of the table that this run processes (one gene per run)."""
    genes = {line.strip().split(".")[0] for line in subset.read_text().splitlines()
             if line.strip() and not line.startswith("#")}
    events = []
    with open(table, newline="") as handle:
        for row in csv.DictReader(handle):
            gene = (row.get("ENSG") or row.get("GeneID") or "").strip().split(".")[0]
            event = (row.get("EVENT") or "").strip()
            if event and gene in genes and gene == output_base.name:
                events.append(event)
    return events


def report_status(subset: Path, table: Path, output_base: Path) -> None:
    """One verdict per event in status.txt, and a summary on screen.

    Nextflow drops a failed event from its channel without a word
    (errorStrategy 'ignore'), so this runs outside the pipeline: whatever
    happened inside, an event leaves with OK or with a reason.
    """
    gene = output_base.name
    dated, failed = 0, []
    for event in event_ids(subset, table, output_base):
        folder = output_base / "Shire" / event
        folder.mkdir(parents=True, exist_ok=True)
        status = folder / "status.txt"
        if not status.exists():
            if (folder / "phylogeny" / "dating.txt").exists():
                status.write_text("OK\tdates\tDATED\t\n")
            else:
                status.write_text("FAILED\tunknown\tNO_DATING\tno dating.txt and no recorded "
                                  "cause: see .command.err in the Nextflow work directory\n")
        line = status.read_text().rstrip("\n")
        if line.startswith("OK"):
            dated += 1
        else:
            failed.append(f"{gene}/{event}\t{line}")
    print(f"[STATUS] {dated} dated, {len(failed)} failed")
    for line in failed:
        print(f"[STATUS] {line}")


def show_paths(args: argparse.Namespace) -> int:
    pipeline_dir = args.pipeline_dir.resolve()
    print(f"pipeline_dir={pipeline_dir}")
    print(f"nextflow_script={pipeline_dir / 'Shire_main.nf'}")
    print(f"nextflow_config={pipeline_dir / 'nextflow_shire.config'}")
    return 0


def add_shared_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--subset", type=Path, required=True,
                        help="Text file listing the gene IDs to process, one per line")
    parser.add_argument("--table", type=Path, required=True,
                        help="Event table (CSV: ENSG, EVENT, Locus, TranscriptID_CAN, TranscriptID_ALT)")
    parser.add_argument("--mode", choices=["c", "m"], required=True,
                        help="c = cassette exon, m = mutually exclusive exons")
    parser.add_argument("--output-base", type=Path, default=None,
                        help="The gene folder holding thoraxe/; results are written under it")
    parser.add_argument("--base-dir", type=Path, default=None,
                        help="Directory holding the pipeline scripts (default: the pipeline directory)")
    parser.add_argument("--profile", default=None, help="Nextflow profile, e.g. slurm")
    parser.add_argument("--resume", action="store_true", help="Resume a previous Nextflow run")
    parser.add_argument("--work-dir", type=Path, default=None, help="Nextflow work directory (NXF_WORK)")
    parser.add_argument("--nextflow-args", default="", help="Extra arguments passed straight to nextflow")


def add_run_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--msa", action=MsaAction, dest="msa", metavar="LABEL=FILE", default=None,
                        help="Input alignment of one form: --msa can=FILE, and --msa alt=FILE in mode m. "
                             "The first sequence must be the query written by `shire prepare`.")
    parser.add_argument("--msa-input-path", type=Path, default=None,
                        help="Gene folder holding a single gene-family alignment (.fas/.fasta/.fa/.a3m). "
                             "The query is identified inside it by best match against the ThorAxe transcripts.")
    parser.add_argument("--start-from", choices=["full", "transcripts", "align", "dates"], default="full",
                        help="Entry point: align and dates reuse what is already in the event folder")
    parser.add_argument("--no-run-noncritical", action="store_true",
                        help="Skip the optional A3M annotation and entropy plots")

    group = parser.add_argument_group("homologue filtering")
    group.add_argument("--filter-evalue", type=float, default=None,
                       help="E-value threshold on the event region (default 1e-4, from the config)")
    group.add_argument("--filter-bit", type=float, default=None, help="Bitscore threshold")
    group.add_argument("--filter-bit-res", type=float, default=None, help="Per-residue bitscore threshold")
    group.add_argument("--all-path", action="store_true",
                       help="Align every s-exon of the canonical path, not only the two flanks")
    group.add_argument("--all-path-and-filter", action="store_true",
                       help="As --all-path, and keep the unfiltered alignments and per-s-exon HMMs")
    group.add_argument("--absence-flancs-adjacents", action="store_true",
                       help="Mode c: derive the absent form from thoraxe/path_table.csv instead of "
                            "the ASE table. A gene counts as absent only if one of its paths has the "
                            "event's upstream flanking s-exon immediately followed by the downstream "
                            "one, flanks read on the query. Use it when thoraxe has no event row for "
                            "the cassette, which is the case for micro-exons: their s-exon is "
                            "query-specific and never clustered, so AlternativePathGenes is empty.")
    group.add_argument("--lvl-filter-del", type=int, choices=[0, 1, 2], default=None,
                       help="Mode c: which absences are kept. 2 = matching both flanking s-exons "
                            "(default), 1 = all but those matching neither, 0 = all")

    group = parser.add_argument_group(
        "form assignment (mode m)",
        "Left unset, each of these takes the value declared in "
        "pipeline/nextflow_shire.config, which is where the defaults live.")
    group.add_argument("--assign", choices=["vote", "softmax"], default=None,
                       help="How the homologue pool is split between CAN and ALT")
    group.add_argument("--vote-kl-thr", dest="vote_kl_thr", type=float, default=None,
                       help="Minimum KL weight for a column to vote")
    group.add_argument("--vote-floor", dest="vote_floor", type=float, default=None,
                       help="Minimum residue frequency to read a column")
    group.add_argument("--vote-mincov", dest="vote_mincov", type=float, default=None,
                       help="Fraction of the voting columns a sequence must read")
    group.add_argument("--vote-min-agree", dest="vote_min_agree", type=int, default=None,
                       help="Vote margin, absolute floor")
    group.add_argument("--vote-agree-frac", dest="vote_agree_frac", type=float, default=None,
                       help="Vote margin as a fraction of the voting columns")

    group = parser.add_argument_group("dating")
    group.add_argument("--timetree-dir", type=Path, default=None,
                       help="TimeTree directory (Time_tree/*.nwk + ncbi_taxonomy/{names,nodes,merged}.dmp); "
                            "required by hard_dollo and pastml, and for a ColabFold MSA")
    group.add_argument("--ott-dir", type=Path, default=None,
                       help="Open Tree taxonomy directory (taxonomy.tsv + synonyms.tsv). "
                            "Defaults to $SHIRE_OTT_DIR")
    group.add_argument("--reconstruction-method", choices=["sankoff", "hard_dollo", "pastml", "fitch"],
                       default=None,
                       help="Ancestral reconstruction (default: hard_dollo in mode c, or sankoff when "
                            "--timetree-dir holds no TimeTree tree; fitch in mode m)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="shire",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--pipeline-dir", type=Path, default=_default_pipeline_dir(),
                        help="Directory containing Shire_main.nf and its companion scripts")

    subparsers = parser.add_subparsers(dest="command", required=True)

    prepare = subparsers.add_parser(
        "prepare",
        help="Write the query FASTA of each form and stop",
        description="Select the query transcript of each form and write its sequence to "
                    "<output-base>/Shire/<event>/fastas_for_query/<label>/transcript.fasta. "
                    "Build one MSA per query, then call `shire run --msa ...`.")
    add_shared_arguments(prepare)
    prepare.set_defaults(func=run_pipeline, start_from="full", msa=None, msa_input_path=None,
                         filter_evalue=None, filter_bit=None, filter_bit_res=None,
                         lvl_filter_del=None, absence_flancs_adjacents=False,
                         all_path=False, all_path_and_filter=False,
                         assign=None, vote_kl_thr=None, vote_floor=None, vote_mincov=None,
                         vote_min_agree=None, vote_agree_frac=None, timetree_dir=None,
                         ott_dir=None, reconstruction_method=None, no_run_noncritical=False)

    run = subparsers.add_parser("run", help="Run the pipeline on alignments you provide")
    add_shared_arguments(run)
    add_run_arguments(run)
    run.set_defaults(func=run_pipeline)

    paths = subparsers.add_parser("paths", help="Print the resolved pipeline paths")
    paths.set_defaults(func=show_paths)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command in ("prepare", "run"):
        args.run_noncritical = not args.no_run_noncritical

    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
