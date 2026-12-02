"""Mixed edit response by counting paths of a smaller binary digraph."""
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fermat_signed_collatz_triangle_probe_20261202"))
from returns_check import board


def digraph_height(rows):
    n = len(rows)
    full = (1 << n)-1
    incoming = [sum(1 << j for j in range(n) if rows[j] >> i & 1) for i in range(n)]
    paths = [[0]*n for _ in range(full+1)]
    for s in range(1, full+1):
        for i in range(n):
            if s >> i & 1:
                rest = s ^ (1 << i)
                prev = incoming[i] & rest
                count = int(not rest)
                while prev:
                    bit = prev & -prev
                    count += paths[rest][bit.bit_length()-1]
                    prev ^= bit
                paths[s][i] = count
    return sum(paths[full])


def joint_count(rows, oriented):
    succ, pred = {}, {}
    for a, b in oriented:
        if a in succ or b in pred:
            return 0
        succ[a], pred[b] = b, a
    starts = [i for i in range(len(rows)) if i not in pred]
    ends, used = [], 0
    for i in starts:
        used += 1
        while i in succ:
            i = succ[i]
            used += 1
        ends.append(i)
    if used != len(rows):
        return 0
    contracted = [sum(1 << j for j, front in enumerate(starts)
                      if i != j and (rows[back] >> front & 1)) for i, back in enumerate(ends)]
    return digraph_height(contracted)


def terms(rows, old):
    for bits in product((0, 1), repeat=len(old)):
        oriented = [(b, a) if bit else (a, b) for bit, (a, b) in zip(bits, old)]
        yield bits, (-1)**(len(old)-sum(bits)), joint_count(rows, oriented)


def difference(rows, old):
    value = 0
    for bits in product((0, 1), repeat=len(old)):
        changed = list(rows)
        for bit, (a,b) in zip(bits,old):
            if bit:
                changed[a] ^= 1 << b
                changed[b] ^= 1 << a
        value += (-1)**(len(old)-sum(bits))*digraph_height(changed)
    return value


if __name__ == "__main__":
    rows = board([39*pow(61090,i,65537)%65537 for i in range(13)],65537)
    table = tuple(terms(rows, ((5,10),(12,11))))
    assert sum(sign*value for bits,sign,value in table) == 4060
    print("13-site contracted contributions", table)
    # Every edit set on the four-site board, including stars, cycles and mixed orientations.
    checked = 0
    for word in range(64):
        pairs = list(combinations(range(4),2))
        rows = [0]*4
        for j,(a,b) in enumerate(pairs):
            if word >> j & 1:
                a,b=b,a
            rows[a] |= 1 << b
            pairs[j]=(a,b)
        for size in (1,2,3):
            for arcs in combinations(pairs,size):
                assert sum(s*v for _,s,v in terms(rows, arcs)) == difference(rows, arcs)
                checked += 1
    print("four-site finite differences checked",checked)
