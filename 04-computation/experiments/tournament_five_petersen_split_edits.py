"""Exhaustive split/flip assignments on the five-residue Gaussian chart."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod

PAIRS = tuple(combinations(range(5), 2))
PERMS = tuple(permutations(range(5)))
FULL = (1 << 10)-1


def check(ok, *where):
    if not ok:
        raise AssertionError(where)


def canonical(t):
    rows = [[0]*5 for _ in range(5)]
    for k, (a, b) in enumerate(PAIRS):
        rows[a][b] = (t >> k) & 1
        rows[b][a] = 1-rows[a][b]
    return min(sum(rows[p[a]][p[b]] << k for k, (a, b) in enumerate(PAIRS))
               for p in PERMS)


CLASS = tuple(canonical(t) for t in range(FULL+1))
TYPES = sorted(set(CLASS))
DUAL = {a: CLASS[a ^ FULL] for a in TYPES}
FLIPS = {a: Counter(CLASS[a ^ (1 << k)] for k in range(10)) for a in TYPES}


def pair_bit(a, b):
    return 1 << PAIRS.index(tuple(sorted((a % 5, b % 5))))


def quad(j):
    p = (j, j+1, j+3, j+2, j)
    return tuple(pair_bit(a, b) for a, b in zip(p, p[1:]))


def path_form(x, y, j):
    # The uncontracted spokes carry no signs.
    pos, coeff = 0, [0]*10
    for step, length in [(1, j), (2 if y > 0 else -2, abs(y)), (1, x-j)]:
        for _ in range(length):
            a, b = pos % 5, (pos+step) % 5
            coeff[pair_bit(a,b).bit_length()-1] += 1 if a < b else -1
            pos += step
    return tuple(coeff)


def check_support():
    for x, y in [(6, -4), (4, 6)]:
        forms = [path_form(x, y, j) for j in range(x+1)]
        for i, j in product(range(x+1), repeat=2):
            check((forms[i] == forms[j]) == ((i-j) % 5 == 0))
        for j, (f, g) in enumerate(zip(forms, forms[1:])):
            delta = tuple(b-a for a, b in zip(f, g))
            support = {1 << k for k, a in enumerate(delta) if a}
            check(support == set(quad(j)) and max(map(abs, delta)) == 1)


def walks():
    singles = [x for x in TYPES if DUAL[x] == x]
    pairs = [x for x in TYPES if DUAL[x] != x]
    check((len(singles), len(pairs)) == (8, 4))
    for a, b in permutations(pairs, 2):
        if a == DUAL[b]:
            continue
        for order in permutations(singles):
            first = (a,b)+order[:3]+(DUAL[a],DUAL[b])
            yield first, order[3:]


def chains(route):
    # A fixed labeled starting board, with no relabeling between edits.
    def extend(word, masks, used):
        j = len(masks)
        if j+1 == len(route):
            yield masks
            return
        for bit in quad(j):
            if not (bit & used) and CLASS[word ^ bit] == route[j+1]:
                yield from extend(word ^ bit, masks+(bit,), used | bit)
    for t, k in enumerate(CLASS):
        if k == route[0]:
            for seq in extend(t, (), 0):
                yield t, seq


def multiplicity(rows):
    return prod(FLIPS[a][b]*FLIPS[b][a] for row in rows for a, b in zip(row,row[1:]))


def run():
    check_support()
    for t in range(FULL+1):
        check(Counter(CLASS[t ^ (1 << k)] for k in range(10)) == FLIPS[CLASS[t]])
    candidates = 0
    valid = {}
    for rows in walks():
        candidates += 1
        if all(b in FLIPS[a] for row in rows for a, b in zip(row,row[1:])):
            valid[rows] = multiplicity(rows)
    check(candidates == 322560 and len(valid) == 48)
    hist = Counter(valid.values())
    check(hist == {19440: 8, 25920: 16, 32400: 16, 77760: 8})
    print('candidates', candidates, 'adjacent', len(valid), 'weights', sorted(hist.items()))
    first, second = (2,4,12,8,10,11,9), (0,5,40,41,76)
    orbit = {(tuple(DUAL[t] if c else t for t in a), b)
             for a,b,c in product((first, first[::-1]), (second, second[::-1]), (0,1))}
    check({r for r in valid if valid[r] == 77760} == orbit)
    table = {row: list(chains(row)) for rows in valid for row in rows}
    feasible, joint = [], []
    for a, b in valid:
        if table[a] and table[b]:
            feasible.append((a,b))
        for (t,x), (s,y) in product(table[a],table[b]):
            if len(set(x+y)) == 10:
                joint.append((a,b,t,s,x,y))
    check(len(feasible) == 8 and len(joint) == 8)
    check({(t,s) for _,_,t,s,_,_ in joint} ==
          set(product((585,438), (76,105,918,947))))
    for a,b,t,s,x,y in joint:
        check(x == (2,32,8,64,16,1) and y == (128,512,256,4))
        check(a == ((4,2,10,12,8,9,11) if t == 585 else (9,11,10,12,8,4,2)))
        check(b == (76,41,40,5,0))
    print('distinct within each', len(feasible), 'global class assignments',
          len({r[:2] for r in joint}), 'global labeled lifts', len(joint))
    print('witness', next(r for r in joint if r[2:4] == (585,76)))


if __name__ == '__main__':
    run()
