"""Count directed Hamiltonian paths from an upper triangle in row order."""
from functools import lru_cache
from itertools import combinations, permutations
import sys


def path_count(n, word):
    incoming = [0]*n
    pairs = list(combinations(range(n), 2))
    assert len(word) == len(pairs)
    for bit, (u,v) in zip(word, pairs):
        if bit == "0":
            u, v = v, u
        incoming[v] |= 1 << u

    @lru_cache(None)
    def ending(mask, v):
        prior = mask ^ (1 << v)
        if not prior:
            return 1
        tails = prior & incoming[v]
        total = 0
        while tails:
            bit = tails & -tails
            total += ending(prior, bit.bit_length()-1)
            tails ^= bit
        return total
    return sum(ending((1 << n)-1, v) for v in range(n))


def check_apex():
    # 0..3 and 4..7 are the two blocks. The marked apex is 8.
    def arc(i, j):
        if i == 8:
            return j < 4
        if j == 8:
            return i >= 4
        return i < j
    good = [p for p in permutations(range(9))
            if all(arc(i,j) for i,j in zip(p,p[1:]))]
    records = set()
    for p in good:
        k = p.index(8)
        if 0 < k < 8:
            before, after = p[:k], p[k+1:]
            records.add((sum(1 << (i-4) for i in before if i >= 4),
                         sum(1 << i for i in after if i < 4)))
    def flip(x):
        return 15 ^ x if x != 15 else x
    orbits = {frozenset(((x,y), (flip(x),flip(y)))) for x,y in records}
    assert len(good) == 227 and len(records) == 225
    assert sum(len(o) == 2 for o in orbits) == 112 and len(orbits) == 113
    print("Marked 9-site tournament: 227 paths, 225 internal, 112 pairs, 113 orbits.")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        n = int(sys.argv[1])
        found = {}
        count = 0
        for word in sys.stdin:
            word = word.strip()
            if not word:
                continue
            count += 1
            h = path_count(n, word)
            if h in (15, 112, 113) and h not in found:
                found[h] = word
        print(n, count, found)
    else:
        check_apex()
        assert path_count(5, "1100110111") == 15
        assert path_count(7, "111001111011110111111") == 113
        residues = {k*k % 113 for k in range(1, 113)}
        assert len(residues) == 56 and {2, 15, 112} <= residues
        for t in range(1, 113):
            count = len(residues & {(x+t) % 113 for x in residues})
            assert count == (27 if t in residues else 28)
        print("Ordinary path witnesses: 15 on 5 sites, 113 on 7. Paley intersections: 27/28.")
