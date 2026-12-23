"""Five-name matrix orbits. Work only on the C3 and C5 fixed sets and use Burnside."""
from itertools import combinations, permutations, product
from collections import Counter


def cycles(p):
    left = set(range(len(p)))
    while left:
        x = min(left)
        orbit = []
        while x in left:
            left.remove(x)
            orbit.append(x)
            x = p[x]
        yield orbit


def constant_words(p, alphabet):
    parts = list(cycles(p))
    for letters in product(range(alphabet), repeat=len(parts)):
        word = [0]*len(p)
        for block, letter in zip(parts, letters):
            for i in block:
                word[i] = letter
        yield tuple(word)


V = tuple(range(5))
group = list(permutations(V))
pairs = list(combinations(V, 2))
coords = list(product(V, repeat=2))
gens = [(1, 2, 0, 3, 4), (1, 2, 3, 4, 0)]


def actions(p):
    cell = [coords.index((p[i], p[j])) for i, j in coords]
    pair = [pairs.index(tuple(sorted((p[i], p[j])))) for i, j in pairs]
    reverse = [k for k, (i, j) in enumerate(pairs) if p[i] > p[j]]
    return cell, pair, reverse


perms = {p: actions(p) for p in group}
total, rem = divmod(sum(2**len(list(cycles(x[0]))) for x in perms.values()), 120)
assert (total, rem) == (291968, 0)


def fixed(p, dual):
    cell, pair, _ = perms[p]
    if dual:
        # Off-diagonal colors 0=00, 1=11, 2=unmarked variable, 3=marked variable.
        for diag in constant_words(p, 2):
            for edges in constant_words(pair, 4):
                yield diag + edges
    else:
        yield from constant_words(cell, 2)


def census(dual):
    seen = set()
    rows = Counter()
    tournament = Counter()
    for p in gens:
        for w in fixed(p, dual):
            if w in seen:
                continue
            stabilizer = 0
            odd = False
            for g, (cell, pair, reverse) in perms.items():
                if dual:
                    image = tuple(w[i] for i in g) + tuple(w[5+i] for i in pair)
                else:
                    image = tuple(w[i] for i in cell)
                seen.add(image)
                if image == w:
                    stabilizer += 1
                    if dual and sum(w[5+i] == 3 for i in reverse) % 2:
                        odd = True
            if odd:
                continue
            tag = int(stabilizer % 3 == 0) + 2*int(stabilizer % 5 == 0)
            assert tag
            rows[tag] += 1
            base = (not any(w[:5]) and min(w[5:]) >= 2) if dual else (
                not any(w[6*i] for i in V) and all(w[5*i+j] != w[5*j+i] for i, j in pairs))
            if base:
                tournament[tag] += 1
    rows[0] = total - sum(rows.values())
    tournament[0] = 12 - sum(tournament.values())
    return [[r[i] for i in range(4)] for r in (rows, tournament)]


def widths():
    # All 2^10 graphs, A5 acting by natural relabeling.
    alt = [(pair, rev) for _, pair, rev in perms.values() if len(rev) % 2 == 0]
    out = Counter()
    for w in product(range(2), repeat=10):
        stab = [rev for pair, rev in alt if tuple(w[i] for i in pair) == w]
        if any(sum(w[i] for i in rev) % 2 for rev in stab):
            out[60//len(stab)] += 1
    return {k: v//k for k, v in out.items()}


if __name__ == "__main__":
    ordinary, dual = census(False), census(True)
    assert ordinary == [[291144, 812, 8, 4], [7, 4, 1, 0]]
    assert dual == [[291146, 810, 6, 6], [8, 3, 0, 1]]
    print("matrix / tournament", ordinary)
    print("signed dual / even graph", dual)
    counts = widths()
    assert set(counts) == {6, 10, 30}
    print("A5 odd-sign orbits by width", sorted(counts.items()))
