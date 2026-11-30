"""Recompute minimum orders and equal-response sibling flip distances through order 9."""
from collections import defaultdict
from itertools import combinations, permutations
from pathlib import Path
import subprocess
import tempfile

EXPECTED_ORDERS = [(7,9), (7,8), (8,9), (8,9), (7,9), (7,9), (9,9), (7,9)]
EXPECTED_SIBLINGS = [(3,6), (5,6), (2,6), (6,7)]


def census(scanner):
    boards = defaultdict(list)
    for n, expected in [(5,12), (6,56), (7,456), (8,6880), (9,191536)]:
        with subprocess.Popen(['gentourng', '-q', str(n)], stdout=subprocess.PIPE) as generator:
            scan = subprocess.run([str(scanner), str(n)], stdin=generator.stdout,
                                  capture_output=True, text=True, check=True)
            assert generator.wait() == 0
        assert int(scan.stderr) == expected
        for line in scan.stdout.splitlines():
            n, a, m, slope, i, j, word = line.split()
            n, a, m, slope, i, j = map(int, (n, a, m, slope, i, j))
            arcs = {((u,v) if bit == '1' else (v,u))
                    for (u,v), bit in zip(combinations(range(n), 2), word)}
            first = (i,j) if (i,j) in arcs else (j,i)
            lab = first + tuple(v for v in range(n) if v not in first)
            boards[a, m, n, slope].append((lab, arcs))
    return boards


def code(arcs, lab):
    return sum(1 << k for k, (u,v) in enumerate(combinations(lab, 2)) if (u,v) in arcs)


def distance(a, m, boards, oriented):
    best = 100
    for (b, factor, n, slope), lower in boards.items():
        if (b, factor) != (a, m): continue
        upper = [code(arcs, lab) for lab, arcs in boards.get((a+2, m, n, slope), ())]
        if not upper: continue
        for lab, arcs in lower:
            for first in (lab[:2],) if oriented else (lab[:2], lab[:2][::-1]):
                for rest in permutations(lab[2:]):
                    mask = code(arcs, first+rest)
                    best = min(best, min((mask ^ top).bit_count() for top in upper))
    return best


def main():
    with tempfile.TemporaryDirectory() as tmp:
        scanner = Path(tmp)/'core_scan'
        subprocess.run(['c++', '-O3', '-std=c++17', str(Path(__file__).with_name('core_scan.cpp')),
                        '-o', str(scanner)], check=True)
        boards = census(scanner)
    available9 = lambda a: {slope//238 for b,m,n,slope in boards if (b,m,n)==(a,7,9)}
    assert available9(41) == {8} and available9(55) == {16}
    for a, expected in zip(range(41, 56, 2), EXPECTED_ORDERS):
        orders = tuple(min(n for (b, m, n, slope) in boards if (b,m)==(a,f)) for f in (1,7))
        print(a, 'orders', orders)
        assert orders == expected
    for a, expected in zip(range(41, 55, 4), EXPECTED_SIBLINGS):
        gains = tuple(distance(a, m, boards, oriented=False) for m in (1,7))
        print(a, a+2, 'minimum flip distances', gains)
        assert gains == expected
    assert distance(49, 7, boards, oriented=True) == 7


if __name__ == '__main__':
    main()
