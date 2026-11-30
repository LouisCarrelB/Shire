#!/usr/bin/env python3
"""Place a user-provided MSA where the aligner expects it.

Shire does not build the homologue alignments. TRANSCRIPTS writes the query
sequence of each form to fastas_for_query/<label>/transcript.fasta; the user
runs ColabFold (or any other search) on it and hands the result back with
--msa_can / --msa_alt. This script copies that alignment to
msas_input/<label>/0.a3m, carries over the query description written by
TRANSCRIPTS, and refuses an alignment that was not built from that query.

The last check matters: in mode m the CAN and ALT alignments are
interchangeable on disk but not in the analysis, and swapping them produces a
run that completes normally with the two forms inverted.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

from Bio import SeqIO

from shire_headers import strip as strip_shire_annotations
from workflow_a3m_transcript import convert_alignment_to_a3m

# Gap characters of the A3M/FASTA conventions. Lowercase letters mark
# insertions relative to the query in the non-query rows of an A3M; the query
# row itself carries neither gaps nor lowercase, so stripping both is safe.
_GAPS = str.maketrans("", "", "-.")


def ungapped(sequence: str) -> str:
    return sequence.translate(_GAPS).upper().rstrip("*")


def first_record(path: Path):
    for record in SeqIO.parse(str(path), "fasta"):
        return record
    return None


def first_difference(left: str, right: str) -> str:
    for index, (a, b) in enumerate(zip(left, right), start=1):
        if a != b:
            return f"position {index}: MSA has {a}, query has {b}"
    return f"identical over {min(len(left), len(right))} residues, then lengths diverge"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--msa", required=True, type=Path,
                        help="Alignment built from the query of this label (.a3m, .fasta, .fas, .fa)")
    parser.add_argument("--query", required=True, type=Path,
                        help="fastas_for_query/<label>/transcript.fasta written by TRANSCRIPTS")
    parser.add_argument("--info", required=True, type=Path,
                        help="fastas_for_query/<label>/info.txt written by TRANSCRIPTS")
    parser.add_argument("--out-dir", required=True, type=Path,
                        help="msas_input/<label>")
    parser.add_argument("--label", default="can", help="can or alt")
    parser.add_argument("--keep-input-annotations", action="store_true",
                        help="Keep any status=/bit_*/Evalue_*/uid= fields already present in the "
                             "input headers instead of stripping them.")
    parser.add_argument("--allow-query-mismatch", action="store_true",
                        help="Downgrade the query check to a warning. Only for an alignment "
                             "you trimmed yourself and know to be the right form.")
    args = parser.parse_args()

    for path, what in ((args.msa, f"input MSA (--msa_{args.label})"),
                       (args.query, "query FASTA"),
                       (args.info, "query info")):
        if not path.is_file():
            print(f"[ERROR] missing {what}: {path}", file=sys.stderr)
            return 1

    query_record = first_record(args.query)
    msa_record = first_record(args.msa)
    if query_record is None:
        print(f"[ERROR] empty query FASTA: {args.query}", file=sys.stderr)
        return 1
    if msa_record is None:
        print(f"[ERROR] no sequence in {args.msa}", file=sys.stderr)
        return 1

    expected = ungapped(str(query_record.seq))
    found = ungapped(str(msa_record.seq))

    if expected != found:
        message = (
            f"[ERROR] the first sequence of {args.msa} is not the '{args.label}' query.\n"
            f"        expected {len(expected)} aa (from {args.query})\n"
            f"        found    {len(found)} aa (record '{msa_record.id}')\n"
            f"        {first_difference(found, expected)}\n"
            f"        An MSA must start with the query it was built from. If you are in mode m,\n"
            f"        check that --msa_can and --msa_alt are not swapped."
        )
        if not args.allow_query_mismatch:
            print(message, file=sys.stderr)
            return 1
        print(message.replace("[ERROR]", "[WARN] "), file=sys.stderr)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    staged = args.out_dir / "0.a3m"
    convert_alignment_to_a3m(args.msa, staged)
    shutil.copyfile(args.info, args.out_dir / "info.txt")

    depth = 0
    stripped = 0
    if args.keep_input_annotations:
        depth = sum(1 for line in open(staged) if line.startswith(">"))
    else:
        tmp = staged.with_suffix(".a3m.tmp")
        with open(staged) as src, open(tmp, "w") as dst:
            for line in src:
                if not line.startswith(">"):
                    dst.write(line)
                    continue
                depth += 1
                cleaned = strip_shire_annotations(line.rstrip("\n"))
                if cleaned != line.rstrip("\n"):
                    stripped += 1
                dst.write(cleaned + "\n")
        tmp.replace(staged)

    note = ""
    if stripped:
        note = (f"; stripped annotations left by an earlier run from {stripped} headers")
    print(f"[OK] {args.label}: {args.msa.name} -> {staged} "
          f"({depth} sequences, query {len(expected)} aa{note})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
