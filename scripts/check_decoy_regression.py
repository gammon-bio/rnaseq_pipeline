#!/usr/bin/env python3
"""
Decoy regression check: compare per-gene read counts from the same reads
quantified against a decoy-aware index and a transcriptome-only (no-decoy) index.

Salmon 1.11.x/1.12.x could discard reads when the index contained genome decoys,
mostly for minus-strand genes. With a fixed Salmon, a gene's reads should be about
the same with and without decoys. For each gene this script sums NumReads over the
gene's transcripts in both quant.sf files and reports

    ratio = decoy_reads / nodecoy_reads

A gene passes when |ratio - 1| <= tolerance. The script exits nonzero if any gene
is out of tolerance, missing (not in the FASTA or none of its transcripts in a
quant.sf), or has zero reads without decoys (ratio undefined).

Gene symbols come from the `gene_symbol:` field of Ensembl cDNA FASTA headers;
transcript IDs are the first whitespace-separated token of each header (as Salmon
names them in quant.sf).

Usage:
  python scripts/check_decoy_regression.py \\
      --decoy out_decoy/quant.sf --nodecoy out_nodecoy/quant.sf \\
      --fasta Mus_musculus.GRCm39.cdna.all.fa.gz [--genes Rhob Purb Junb Ier2 Jun] [--tolerance 0.05]

Python standard library only.
"""

import argparse
import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path

DEFAULT_GENES = ["Rhob", "Purb", "Junb", "Ier2", "Jun"]
DEFAULT_TOLERANCE = 0.05


def open_text(path: Path):
    """Open plain or gzipped text."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "rt")


def transcripts_by_symbol(fasta: Path, wanted: set) -> dict:
    """Map gene symbol -> set of transcript IDs, for the wanted symbols only."""
    out = defaultdict(set)
    with open_text(fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            fields = line[1:].split()
            if not fields:
                continue
            tx = fields[0]
            for f in fields[1:]:
                if f.startswith("gene_symbol:"):
                    sym = f[len("gene_symbol:"):]
                    if sym in wanted:
                        out[sym].add(tx)
                    break
    return out


def read_quant(path: Path) -> dict:
    """Map transcript Name -> NumReads from a Salmon quant.sf."""
    reads = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = {"Name", "NumReads"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing column(s) {sorted(missing)}")
        for row in reader:
            reads[row["Name"]] = float(row["NumReads"])
    return reads


def compare(genes, tx_map, decoy, nodecoy, tolerance):
    """Return a list of per-gene result dicts."""
    rows = []
    for g in genes:
        txs = tx_map.get(g, set())
        row = {"gene": g, "n_tx": len(txs), "nodecoy": None, "decoy": None,
               "ratio": None, "status": "OK"}
        if not txs:
            row["status"] = "MISSING (not in FASTA)"
            rows.append(row)
            continue
        in_nd = [t for t in txs if t in nodecoy]
        in_d = [t for t in txs if t in decoy]
        if not in_nd or not in_d:
            which = [n for n, present in (("no-decoy", in_nd), ("decoy", in_d)) if not present]
            row["status"] = "MISSING (no transcripts in {} quant.sf)".format(" and ".join(which))
            rows.append(row)
            continue
        nd = sum(nodecoy[t] for t in in_nd)
        d = sum(decoy[t] for t in in_d)
        row["nodecoy"], row["decoy"] = nd, d
        if not (math.isfinite(nd) and math.isfinite(d)):
            row["status"] = "FAIL (non-finite reads)"
        elif nd <= 0:
            row["status"] = "FAIL (zero no-decoy reads)"
        else:
            ratio = d / nd
            row["ratio"] = ratio
            if abs(ratio - 1.0) > tolerance + 1e-9:  # inclusive limit despite float rounding
                row["status"] = "FAIL (out of tolerance)"
        rows.append(row)
    return rows


def format_table(rows, tolerance) -> str:
    fmt = "{:<10} {:>5} {:>14} {:>14} {:>8}  {}"
    lines = [fmt.format("gene", "n_tx", "nodecoy_reads", "decoy_reads", "ratio", "status")]
    for r in rows:
        lines.append(fmt.format(
            r["gene"], r["n_tx"],
            "NA" if r["nodecoy"] is None else f"{r['nodecoy']:.1f}",
            "NA" if r["decoy"] is None else f"{r['decoy']:.1f}",
            "NA" if r["ratio"] is None else f"{r['ratio']:.3f}",
            r["status"],
        ))
    lines.append(f"pass rule: |decoy/nodecoy - 1| <= {tolerance}")
    return "\n".join(lines)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--decoy", type=Path, required=True, help="quant.sf from the decoy-aware index")
    p.add_argument("--nodecoy", type=Path, required=True, help="quant.sf from the transcriptome-only index")
    p.add_argument("--fasta", type=Path, required=True,
                   help="Ensembl cDNA FASTA (.fa or .fa.gz) with gene_symbol: in headers")
    p.add_argument("--genes", nargs="+", default=DEFAULT_GENES,
                   help="gene symbols to check (default: %(default)s)")
    p.add_argument("--tolerance", type=float, default=DEFAULT_TOLERANCE,
                   help="allowed |decoy/nodecoy - 1| (default: %(default)s)")
    args = p.parse_args(argv)

    for f in (args.decoy, args.nodecoy, args.fasta):
        if not f.is_file():
            print(f"ERROR: file not found: {f}", file=sys.stderr)
            return 2
    if not (math.isfinite(args.tolerance) and args.tolerance >= 0):
        print("ERROR: --tolerance must be a finite number >= 0", file=sys.stderr)
        return 2

    tx_map = transcripts_by_symbol(args.fasta, set(args.genes))
    rows = compare(args.genes, tx_map, read_quant(args.decoy), read_quant(args.nodecoy),
                   args.tolerance)
    print(format_table(rows, args.tolerance))
    bad = [r["gene"] for r in rows if r["status"] != "OK"]
    if bad:
        print(f"RESULT: FAIL ({len(bad)}/{len(rows)} genes): {', '.join(bad)}")
        return 1
    print(f"RESULT: PASS ({len(rows)} genes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
