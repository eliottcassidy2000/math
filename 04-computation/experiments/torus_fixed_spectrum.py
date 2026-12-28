"""Exact inverse at the 359-digit threshold for the six-factor alphabet.

Only the two-cover incidences and published letter profiles are used.
The search is independent of primality certification.  No node totals.
"""
from collections import defaultdict
from functools import reduce
from itertools import combinations, permutations
from math import gcd
from torus_exterior_hits import C, FULL, K, join, port, word
from torus_curved_prefix import RAW, WRAP
from torus_full_digits import C as CORES, transpose

RADIUS = 1 << 260
SCALE = 26*65**37
COUNT = 1_338_625


def original():
    h = word(76, 38381833163542431939262)
    prefix = [h, RAW[1], WRAP[0], WRAP[1], WRAP[1]] + [FULL]*4 + [word(1, 1)]
    middle = [word(76, 37863517286160830006974), RAW[0],
              word(38, 137510028426), RAW[1]]
    bank = [C]*14 + [C[:-1]+(42,)]*14
    return reduce(join, prefix + middle + bank + [word(42, 2199178150376)])


B0, V = port(original())


def edges(w, n):
    out = [0]*n
    assert len(w) == n*(n-1)//2
    for c, (i, j) in zip(w, combinations(range(n), 2)):
        if c == '0':
            i, j = j, i
        out[i] |= 1 << j
    return tuple(out)


def dual(row):
    return tuple(sum(((row[i] >> j) & 1) << i for i in range(len(row)))
                 for j in range(len(row)))


def starts(row):
    # Incidences of nonempty second parts at every cut.
    n = len(row)
    values = [0]*n
    for order in permutations(range(n)):
        for cut in range(n):
            if all((row[order[j-1]] >> order[j]) & 1
                   for j in range(1, n) if j != cut):
                values[order[cut]] += 1
    return values


def alphabet():
    sixes = ("101001111111111", "110011111111110",
             "110111101111110", "111011111110111",
             "110001111111111", "111001111111111")
    families = [(5, 32, [edges('100111', 4)]),
                (19, 256, [edges(s, 6) for s in sixes[:2]]),
                (23, 272, [edges(s, 6) for s in sixes[2:4]]),
                (23, 296, [edges(s, 6) for s in sixes[4:]]),
                (65, 976, list(CORES))]
    letters = {(1, 2): {0: {1}, 1: {0}}}
    neutral = set()
    for g, f, cores in families:
        lookup = defaultdict(set)
        for idx, row in enumerate(cores + list(map(dual, cores))):
            start, end = starts(row), starts(dual(row))
            assert sum(start) == sum(end) == f-g
            for mask in range(1 << len(row)):
                p = sum(x for i, x in enumerate(start) if mask >> i & 1)
                q = sum(x for i, x in enumerate(end) if not (mask >> i & 1))
                lookup[q].add(p)
                if (g, p, q) == (65, 206, 570):
                    neutral.add((idx, mask))
                if (g, p, q) == (65, 911, 0):
                    assert mask == 127
        letters[g, f] = dict(lookup)
        assert g**13 < f**8 and f <= 16*g
    assert neutral == {(0, 17), (1, 33), (2, 66), (3, 66)}
    for row, perm, mask in zip(CORES, [(6, 4, 5, 3, 1, 2, 0),
                                       (6, 5, 4, 3, 2, 1, 0)], (17, 33)):
        assert transpose(row) == dual(row)
        assert sum(1 << perm[i] for i in (1, 6)) == mask
        for i, out in enumerate(dual(row)):
            assert sum(1 << perm[t] for t in range(7) if out >> t & 1) == row[perm[i]]
    return letters


def inventories():
    # F is one power of two times a product of 976, 272, 296.
    # These upper bounds follow by taking the factors one at a time.
    lim = (V-1)//49
    assert lim.bit_length() == 665
    assert 976**67 > lim and 272**83 > lim and 296**81 > lim
    for n65 in range(67):
        for n17 in range(83):
            for n37 in range(81):
                F = 976**n65 * 272**n17 * 296**n37
                power = (lim//F).bit_length()-1
                if power < 0:
                    break
                F <<= power
                if V > 62*F or (V-49*F) % 13:
                    continue
                G0 = 65**n65 * 23**(n17+n37)
                base = (V-49*F)//13
                for n19 in range(power//8 + 1):
                    H = G0 * 19**n19
                    for n5 in range((power-8*n19)//5 + 1):
                        G = H*5**n5
                        if base >= G:
                            yield F, G, base-G


def projected(letters, F, G, Q, center, radius):
    # Stack entries hold prefix factors, signed numerator, remaining
    # product and remaining Q. Test the projections before touching E.
    tol = radius + 10**6*G
    stack = [(1, 1, center, F, G, Q, ())]
    while stack:
        h, u, r, f, g, q, history = stack.pop()
        if f == 1:
            assert g == 1 and q == 0
            yield history
            continue
        for (a, m), table in letters.items():
            if g % a or f % m:
                continue
            k, l = g//a, f//m
            if k > l:
                continue
            y = q*pow(k, -1, m) % m
            if y not in table:
                continue
            rest = (q-y*k)//m
            if not 0 <= rest <= l-k:
                continue
            for x in table[y]:
                new = m*r-u*x*V
                bound = h*m*tol
                if -bound <= new <= a*u*V+bound:
                    stack.append((h*m, u*a, new, l, k, rest,
                                  history+((a, m, x, y),)))


def verify(letters):
    inventories_tested = 0
    kept = set()
    for F, G, Q in inventories():
        inventories_tested += 1
        for seq in projected(letters, F, G, Q, B0, RADIUS):
            assert (F, G, Q) == (original()[1], original()[0], original()[3])
            assert len(seq) == 325 and seq.count(C[:4]) == 30
            kept.add(seq)
    assert inventories_tested == COUNT and len(kept) == 48
    print("inventories, projected survivors", inventories_tested, len(kept))
    # Three short fully tagged runs account for every ordering.
    assert len({s[:84]+s[86:105]+s[109:116]+s[122:] for s in kept}) == 1
    for i, j, n in ((84, 86, 1), (105, 109, 1), (116, 122, 5)):
        for s in kept:
            assert s[i:j].count(FULL[:4]) == n
            assert s[i:j].count(word(1, 0)[:4]) == j-i-n
    profiles = {part[:4]: part for part in [C, FULL, word(1, 0), word(1, 1)]}
    low = {reduce(join, (profiles[letter] for letter in seq)) for seq in kept}
    assert len(low) == 1
    all_low = low.pop()
    high = all_low[:-1]+(all_low[-1]+2*30*65**37,)
    assert port(all_low) == (B0+14*SCALE, V)
    assert port(high) == (B0-16*SCALE, V)
    # A hostile control. Replacing a neutral letter by a fully tagged
    # one keeps both multiplicative factors but violates the exact V.
    shifted = list(next(iter(kept)))
    bad = shifted.index(C[:4])
    shifted[bad] = FULL[:4]
    assert port(reduce(join, (profiles[a] for a in shifted)))[1] != V
    print("exact index range, step", -16, 14, SCALE)
    delta = 2*K*65**8
    assert 16*SCALE+delta < RADIUS and 2*delta < SCALE
    assert [j for j in range(-16, 15) if (delta+j*SCALE) % delta == 0] == [0]
    assert min(abs(delta+j*SCALE) for j in range(-16, 15)) == delta
    print("minimum distance to b1", delta, "minimum absolute error", delta//(2*K))


if __name__ == '__main__':
    catalog = alphabet()
    print("profiles", [(g, f, sum(map(len, lookup.values())))
                       for (g, f), lookup in catalog.items()])
    verify(catalog)
