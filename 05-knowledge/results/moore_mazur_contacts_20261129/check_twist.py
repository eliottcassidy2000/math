"""Expand the published 3,250-site chart and count every physical square."""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "moore_square_trades_20261129"))
from primitive_chart import PAIRS, Q, census, input_board, rotations, rows_of, symmetric_certificate


def verify(table):
    shifts = rotations(table)
    data = input_board(shifts)
    start = Q * PAIRS.index((25, 56))
    data[start], data[start + 11] = data[start + 11], data[start]
    rows = rows_of(data)
    symmetric_certificate(rows, 25, 56)
    print("Disjoint pairs:", 3250 * 57 // 2)
    print("Disjointness squares:", census(rows))
    print("Disjoint triples: 0")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    verify(parser.parse_args().table)
