"""Convert the labeled whole-site entropy table to one lift for absolute edit queries."""
import argparse
import json
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parent.parent
sys.path.insert(0,str(RESULTS / "fermat_signed_collatz_triangle_probe_20261202"))
from round_check import decode
from returns_check import board, cut_entropy


def measured_clock(n, d):
    residues = [d*pow(61090,j,65537) % 65537 for j in range(n)]
    rows = board(residues,65537)
    return [cut_entropy(rows,s) for s in range(1<<n)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--table", type=Path, help="JSON array indexed by labeled subset mask")
    source.add_argument("--clock", nargs=2, type=int, metavar=("SITES","PHASE"),
                        help="generate exact cut ranks for a finite window")
    parser.add_argument("--emit-table", action="store_true")
    args = parser.parse_args()
    table = json.loads(args.table.read_text()) if args.table else measured_clock(*args.clock)
    if args.emit_table:
        print(json.dumps(table))
    else:
        rows = decode(table)
        if any(cut_entropy(rows,s)!=x for s,x in enumerate(table)):
            raise ValueError("decoded lift differs from supplied entropy table")
        print(*rows)
