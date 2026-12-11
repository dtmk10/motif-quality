#!/usr/bin/env python3
"""Embed trimmed motif-site sequences into a site-less (trimmed) TRANSFAC matrix.

RSAT ``convert-matrix --trim`` removes the ``BS`` site lines from a TRANSFAC
matrix.  RSAT ``matrix-quality`` needs those sites to build its matrix-site
distributions and to run k-fold cross-validation.  The trimmed site sequences
are already available as a FASTA produced by ``bedtools getfasta`` from the
trimmed site BED (``results/motif_sites/<dataset>-<motif>.sites``).

This helper re-attaches those sequences to the trimmed matrix, reproducing the
old custom re-attachment that was previously inlined in the trimming module.

The output keeps the original matrix block untouched and appends, before the
final ``//`` terminator, the standard TRANSFAC site block::

    BA  <N> sequences
    XX
    BS  <SEQ>; site_<i>; 1; <width>; 0; p
    ...
    XX
"""

import argparse
import re
import sys


def read_fasta(path):
    """Return a list of uppercased sequences from a (possibly wrapped) FASTA."""
    records = []
    current = []
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    records.append("".join(current))
                    current = []
                continue
            current.append(line.upper())
    if current:
        records.append("".join(current))
    return records


def matrix_width(lines):
    """Count matrix rows (data lines between the ``P0`` header and ``XX``)."""
    start = None
    for index, line in enumerate(lines):
        if line.strip().upper().startswith("P0"):
            start = index + 1
            break
    if start is None:
        raise ValueError("No 'P0' matrix header found in the input matrix.")

    width = 0
    for line in lines[start:]:
        stripped = line.strip()
        if stripped == "":
            continue
        if stripped.upper() == "XX":
            break
        # Matrix rows start with an integer position (e.g. '01' or '1').
        if re.match(r"^\d+(\s|\t)", stripped):
            width += 1
    if width == 0:
        raise ValueError("Could not determine matrix width (no data rows found).")
    return width


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-m", "--matrix", required=True,
                        help="Trimmed TRANSFAC matrix without BS site lines.")
    parser.add_argument("-s", "--sites", required=True,
                        help="FASTA of trimmed site sequences (.sites).")
    parser.add_argument("-o", "--output", required=True,
                        help="Output TRANSFAC matrix with embedded BS site lines.")
    parser.add_argument("--name-prefix", default="site_",
                        help="Prefix for generated site identifiers (default: site_).")
    args = parser.parse_args()

    with open(args.matrix, encoding="utf-8") as handle:
        lines = handle.read().splitlines()

    if any(line.startswith(("BS", "BA")) for line in lines):
        raise SystemExit(
            f"ERROR: '{args.matrix}' already contains BS/BA site lines; refusing to embed twice."
        )

    width = matrix_width(lines)

    sequences = read_fasta(args.sites)
    if not sequences:
        raise SystemExit(f"ERROR: no sequences found in '{args.sites}'.")
    invalid = [seq for seq in sequences if set(seq) - set("ACGT")]
    if invalid:
        raise SystemExit(
            f"ERROR: '{args.sites}' contains non-ACGT site sequences "
            f"(e.g. {invalid[0]!r}); RSAT requires plain ACGT sites."
        )
    wrong = [seq for seq in sequences if len(seq) != width]
    if wrong:
        raise SystemExit(
            f"ERROR: {len(wrong)} site(s) in '{args.sites}' do not match the "
            f"matrix width ({width} columns); first offending length = {len(wrong[0])}."
        )

    # Locate the final terminator and insert the site block just before it.
    terminator = None
    for index in range(len(lines) - 1, -1, -1):
        if lines[index].strip() == "//":
            terminator = index
            break
    if terminator is None:
        raise SystemExit(f"ERROR: no '//' terminator found in '{args.matrix}'.")

    block = [f"BA  {len(sequences)} sequences", "XX"]
    for position, seq in enumerate(sequences):
        block.append(f"BS  {seq}; {args.name_prefix}{position}; 1; {width}; 0; p")
    block.append("XX")

    output_lines = lines[:terminator] + block + lines[terminator:]

    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write("\n".join(output_lines) + "\n")

    print(
        f"Embedded {len(sequences)} sites ({width} nt) from {args.sites} into {args.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
