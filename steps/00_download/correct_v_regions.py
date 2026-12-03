#!/usr/bin/env python3
"""Recompute the framework and CDR coordinates of the lambda V genes in the IgBLAST region file (dog.ndm.imgt) from
AntPack IMGT numbering of each germline, and write the region file with the recomputed coordinates.

IMGT's gapped alignment of the dog lambda V genes is shifted (the second conserved cysteine sits after IMGT position
104), so the coordinates derived from it put the light-chain CDR boundaries in the wrong place. The heavy and kappa
V genes are aligned correctly and keep their coordinates. Runs in the seq2scfv image, which has AntPack.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from antpack import SingleChainAnnotator
from Bio.Seq import Seq

# IMGT positions of FR1, CDR1, FR2, CDR2 and FR3, in the column order of the region file.
IMGT_REGIONS = ((1, 26), (27, 38), (39, 55), (56, 65), (66, 104))
CORRECTED_PREFIX = "IGLV"


def read_germlines(fasta: Path) -> dict[str, str]:
    """Ungapped germline sequences by allele name (second field of the IMGT header)."""
    seqs: dict[str, str] = {}
    name = None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split("|")[1]
            seqs[name] = ""
        else:
            seqs[name] += line.strip().replace(".", "").upper()
    return seqs


def region_coordinates(nt: str, frame: int, annotator: SingleChainAnnotator) -> list[int]:
    """1-based start and stop of each IMGT region on the germline nucleotide sequence."""
    coding = nt[frame:]
    # Stop codons of pseudogenes become X, which AntPack numbers; residue identity does not change the coordinates.
    aa = str(Seq(coding[: len(coding) // 3 * 3]).translate()).replace("*", "X")
    numbering = annotator.analyze_seq(aa)[0]
    coords = []
    for lo, hi in IMGT_REGIONS:
        residues = [i for i, n in enumerate(numbering) if n != "-" and lo <= int(n.rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")) <= hi]
        if not residues:
            raise ValueError(f"no residue numbered {lo}-{hi} in {aa}")
        coords += [frame + 3 * residues[0] + 1, frame + 3 * residues[-1] + 3]
    return coords


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--region-file", type=Path, required=True, help="IgBLAST region file (.ndm.imgt)")
    p.add_argument("--germlines", type=Path, required=True, help="gapped V germlines in IMGT FASTA format")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()

    germlines = read_germlines(args.germlines)
    annotator = SingleChainAnnotator(chains=["H", "K", "L"], scheme="imgt")
    lines = args.region_file.read_text().splitlines()
    out = [lines[0]]
    n_changed = 0
    for line in lines[1:]:
        fields = line.split("\t")
        if fields[0].startswith(CORRECTED_PREFIX):
            coords = list(map(str, region_coordinates(germlines[fields[0]], int(fields[12]), annotator)))
            n_changed += coords != fields[1:11]
            fields[1:11] = coords
        out.append("\t".join(fields))
    args.out.write_text("\n".join(out) + "\n")
    print(f"region coordinates recomputed for {CORRECTED_PREFIX} genes; {n_changed} changed")


if __name__ == "__main__":
    main()
