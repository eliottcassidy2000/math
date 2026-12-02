"""Replay the complete cut-orbit census, interchangeable seeds, and four-site filters."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys


def require(test, message):
    if not test:
        raise ValueError(message)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            j = row.bit_length()
            if j not in basis:
                basis[j] = row
                break
            row ^= basis[j]
    return len(basis)


def boundary(rows, side):
    n = len(rows)
    other = ((1 << n) - 1) ^ side
    block = [row & other for i, row in enumerate(rows) if side >> i & 1]
    extended = [r | (1 << n) for r in block]
    return rank(block), rank(block+[other]), rank(extended), rank(extended+[other])


def raw(rows, left, right):
    return sum(rank([row & t for i, row in enumerate(rows) if s >> i & 1])
               for s,t in ((left,right), (right,left)))


def is_cyclic(rows, triple):
    return all(sum(row >> j & 1 for j in triple) == 1 for i in triple for row in (rows[i],))


def lexical_substitution(rows, block):
    result = []
    width = len(block)
    for r in rows:
        exterior = sum(((1 << width)-1) << (width*j) for j in range(len(rows)) if r >> j & 1)
        index = len(result)//width
        result.extend(exterior | (v << (width*index)) for v in block)
    return result


def module_controls():
    a = (6, 24, 50, 21, 33, 11)
    b = (20, 9, 26, 49, 34, 7)
    for s in range(64):
        require(boundary(a,s) == boundary(b,s), "Bordered signature")
    require(not is_cyclic(a,(0,1,2)) and is_cyclic(b,(0,1,2)), "Separator")
    for rows in (a,b):
        h = sum(all(rows[x] >> y & 1 for x,y in zip(p,p[1:])) for p in permutations(range(6)))
        require(h == 45, "Seed height")
    # Four-site cut on {0,1} versus {2,3}; the forward block is the identity.
    filter4 = (6, 8, 10, 1)
    for n in (3,4):
        pairs = list(combinations(range(n), 2))
        for setting in range(1 << len(pairs)):
            rows = [0]*n
            for k,(i,j) in enumerate(pairs):
                if setting >> k & 1:
                    i,j = j,i
                rows[i] |= 1 << j
            expanded = lexical_substitution(rows, filter4)
            for flags in product(range(3), repeat=n):
                left = sum((z == 0) << i for i,z in enumerate(flags))
                right = sum((z == 1) << i for i,z in enumerate(flags))
                cut = sum((15 if z == 0 else 0 if z == 1 else 3) << (4*i)
                          for i,z in enumerate(flags))
                rest = ((1 << (4*n))-1) ^ cut
                require(raw(expanded,cut,rest) == 4*flags.count(2) + raw(rows,left,right),
                        "Four-site conditional-rank filter")
    print("All seed cuts and every three-way partition of every labeled order-three/four board passed.")


def depth(outcomes, triples, only_height):
    columns = {sum(((deck >> i) & 1) << j for j,(deck,h) in enumerate(outcomes))
               for i in range(triples)}
    @cache
    def optimal(state):
        relevant = [h for j,(deck,h) in enumerate(outcomes) if state >> j & 1]
        if len(relevant) <= 1 or (only_height and len(set(relevant)) == 1):
            return 0
        return 1 + min(max(optimal(state & col), optimal(state & ~col))
                       for col in columns if state & col and state & ~col)
    return optimal((1 << len(outcomes))-1)


def main():
    module_controls()
    if len(sys.argv) != 2:
        raise SystemExit("Pass the compiled entropy_check.cpp executable as a single argument")
    corpus = Path(__file__).resolve().parents[3] / "session212/cycle-spectrum/tournaments8.txt"
    require(sha256(corpus.read_bytes()).hexdigest() ==
            "86df994d7c4f535d1ea7fc7f452c07177a426f5fe12efa37e2134dbe0f192f5b", "Input digest")
    expected = {
        7: ({(1,0):243,(2,1):14,(4,2):7,(8,3):1,(12,4):2}, {(1,0):263,(2,1):4}),
        8: ({(1,0):3481,(2,1):38,(8,3):1}, {(1,0):3512,(2,1):8}),
    }
    for n,(expected_deck, expected_height) in expected.items():
        source = subprocess.check_output([sys.argv[1],str(n),str(corpus)],text=True)
        deck_stats, height_stats = Counter(), Counter()
        for line in source.splitlines():
            outcomes = [tuple(map(int, token.split(':'))) for token in line.split()]
            require(len({deck for deck,h in outcomes}) == len(outcomes), "Height ambiguity within deck")
            triples = n*(n-1)*(n-2)//6
            deck_stats[len(outcomes),depth(outcomes,triples,False)] += 1
            height_stats[len({h for deck,h in outcomes}),depth(outcomes,triples,True)] += 1
        require(deck_stats == expected_deck and height_stats == expected_height, "Census result")
        print(f"n={n}: {sum(deck_stats.values())} cut-function orbits, deck stats {sorted(deck_stats.items())}")
        print(f"n={n}: height stats {sorted(height_stats.items())}")


if __name__ == "__main__":
    main()
