"""The annotation fields Shire writes into sequence headers, and how to remove
them.

Shire annotates the headers of its own alignments: which profile recruited the
sequence, the scores it obtained, a hash of the sequence. Identity_tot_prot is
deliberately not in the list: plot_big_msa already replaces it in place rather
than appending, and in the gene-family route it is information about the input
alignment that the annotation step has no way of recomputing. Two routes bring an already-annotated header back into the pipeline:

- an alignment handed back after a previous run, which is a reasonable way of
  re-running with other thresholds without searching again. Its fields are
  stale — they were computed under the settings of that earlier run;
- in mode m, Redistribution.py writes `uid=` into the alignment descriptions
  before the A3M is annotated, so the field arrives twice in the same run.

Appending on top of either leaves two values of the same field in one header,
sometimes disagreeing, with nothing to say which one a reader should believe.
Both callers strip first and write once.
"""
from __future__ import annotations

import re

FIELDS = re.compile(
    r"(?:^|\s)(?:"
    r"status|alt_label|absence_label|uid"
    r"|bit(?:_res)?_(?:CAN|ALT|PRESENCE|ABSENCE)"
    r"|Evalue(?:_non_hmm)?_(?:CAN|ALT|PRESENCE|ABSENCE)"
    r")=[^\s]*"
)
_EVALUE_PAREN = re.compile(r"\s*\(e-value=[^)]*\)")


def strip(header: str) -> str:
    """Remove Shire's own fields from a header, leave everything else alone.

    The pattern consumes the whitespace in front of each field it removes, so
    no double separator is left behind and the tab-separated metadata of a
    ColabFold header -- the common case, where there is nothing to strip --
    comes back untouched.
    """
    return _EVALUE_PAREN.sub("", FIELDS.sub("", header)).rstrip()
