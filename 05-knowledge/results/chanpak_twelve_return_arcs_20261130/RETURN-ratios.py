"""Uniform upper bounds for B_j/B_k on each surviving cut and matching rank."""
from fractions import Fraction
from math import comb
from pathlib import Path

DATA = Path(__file__).with_name("RETURN-layers.txt")


def ratios(upper, rank):
    rows = [tuple(map(int, line.split())) for line in DATA.read_text().splitlines()]
    result = {}
    lower = 12-upper
    for k in range(3, rank+1):
        removed = k-1
        for j in range(k+1,rank+2):
            values = [
                Fraction(a,b) for n,small,m,r,_,a,b in rows
                if r == j-k and small <= upper-removed and n-1-small <= lower-removed
                and m <= rank-removed
            ]
            result[k,j] = max(values, default=Fraction(0))/comb(j-1,removed)
    return result


if __name__ == "__main__":
    for u,m in [(5,5),(6,5),(6,6)]:
        print(u,m," ".join(f"B{j}/B{k}<={v}" for (k,j),v in ratios(u,m).items()))
