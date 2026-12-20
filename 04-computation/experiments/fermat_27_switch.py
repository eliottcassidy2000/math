"""Exact switches in six consecutive 3-anchored height tests. Requires PARI/GP."""
from functools import lru_cache, reduce
from itertools import combinations
from math import gcd, prod
from operator import xor

from fermat_collatz_minor_paths import odd_step
from fermat_height_labels import certificate_run, check, odd_sign
from fermat_partial_height import FACTORS, certify

BLOCK = (319, 479, 719, 1079, 1619, 2429)
ALL = 63
EDGES = list(combinations(range(6), 2))
BASE = 64 * 3**23


def prefix(z):
    points, exps = [z], []
    for i in range(28):
        q = 3*z + 1
        exps.append((q & -q).bit_length() - 1)
        z = q >> exps[-1]
        check(z == odd_step(points[-1]))
        points.append(z)
    return points, exps


def sign_word(v, p):
    mask = 0
    for i in range(6):
        if v == 0:
            return None
        mask |= odd_sign(v, p) << i
        v = ((3*v+1) * ((p+1)//2)) % p
    return mask


@lru_cache(None)
def local(p):
    # Use the actual point for its own sign word.
    words = {sign_word(BLOCK[0], p): BLOCK[0]}
    check(None not in words)
    for v in range(1, 4097):
        mask = sign_word(v, p)
        if mask is not None:
            words.setdefault(mask, v)
        if len(words) == 64:
            return tuple(words[m] for m in range(64))
    raise AssertionError("incomplete local table")


def simple_quotient(n, p):
    val, rem = divmod(1+pow(2, 1 << n, p*p), p)
    check(rem == 0 and 0 < val < p)
    return val


def prepare(n, ps):
    # Actual odd start 27+2^39*R*c with R=F_n/prod(ps).
    # Precompute CRT contributions to c for all sign words.
    M = prod(ps)
    tab = []
    for p in ps:
        other = M//p
        R = simple_quotient(n, p)*pow(other, -1, p) % p
        crt = other*pow(other, -1, p)
        c = [(v-BLOCK[0])*pow(BASE*R, -1, p)*crt % M for v in local(p)]
        check(all((BLOCK[0]+BASE*R*a) % p == v for a,v in zip(c, local(p))))
        tab.append(c)
    return M, tab


def two_axes(all_ps):
    used = []
    for n, factors in all_ps.items():
        pair = next(((p, q) for p, q in combinations(factors, 2)
                     if odd_sign(3, p) == odd_sign(3, q)), None)
        if pair is None:
            continue
        used.append(n)
        check(all(gcd(t, 1+pow(2, 1 << n, t)) == 1 for t in BLOCK))
        M, tab = prepare(n, pair)
        starts, cuts = set(), set()
        for x in range(0, 64, 2):
            starts.add((tab[0][x ^ ALL] + tab[1][x]) % M)
            cuts.add((x ^ (x >> 1)) & 31)
        check(len(starts) == 32 and cuts == set(range(32)))
        print(n, "two axes", pair, "distinct paths", len(starts))
    check(used == [9,10,11,12,13,15,16,18,19,25,27,30])


def gram(words):
    return [reduce(xor, (w for w in words if w >> i & 1), 0)
            for i in range(6)]


def three_axes():
    # The first three primes at F12 suffice for any single-edge toggle.
    ps = FACTORS[12][:3]
    M, tab = prepare(12, ps)
    seeds = set()
    for x in range(64):
        for y in range(64):
            words = [ALL ^ x ^ y, ALL ^ x, ALL ^ y]
            seeds.add(sum(a[w] for a,w in zip(tab,words)) % M)
            check(reduce(xor, words) == ALL)
            check(gram(words) == [
                ALL ^ (y if x >> i & 1 else 0) ^ (x if y >> i & 1 else 0)
                for i in range(6)])
    check(len(seeds) == 4096)
    print("F12 two binary controls per point", len(seeds))


def factor(rows):
    # Decompose a symmetric binary matrix with a nonzero diagonal.
    a, words = rows.copy(), []
    while any(a):
        i = next((i for i in range(6) if a[i] >> i & 1), None)
        if i is not None:
            u = a[i]
            words.append(u)
            a = [w ^ (u if w >> i & 1 else 0) for w in a]
        else:
            i = next(i for i in range(6) if a[i])
            j = a[i].bit_length()-1
            u, v = a[i], a[j]
            a = [w ^ (u if w >> j & 1 else 0) ^ (v if w >> i & 1 else 0)
                 for w in a]
            w = words.pop()
            words.extend([w^u, w^v, w^u^v])
    check(len(words) <= 6)
    words += [0]*(6-len(words))
    check(gram(words) == rows)
    return words


def hierarchy():
    from fermat_height_labels import rank

    original = [sign_word(BLOCK[0], p) for p in FACTORS[12]]
    offsets = []
    for k in range(1, 7):
        f = reduce(xor, original[:k])
        pivot = f & -f
        check(f)
        basis = [(1<<i) ^ (pivot if f >> i & 1 else 0)
                 for i in range(6) if (1<<i) != pivot]
        offsets.append((f, basis, gram(original[:k] + [f])))
    check([f for f, _, _ in offsets] == [46,20,15,13,50,18])
    counts = [0]*6
    zero = [0]*6
    for edges in range(1<<15):
        toggle = [0]*6
        for bit, (i, j) in enumerate(EDGES):
            if edges >> bit & 1:
                toggle[i] ^= 1 << j
                toggle[j] ^= 1 << i
        previous = False
        for k, (f, basis, offset) in enumerate(offsets):
            a = [u ^ v for u, v in zip(offset, toggle)]
            if k % 2:
                restricted = []
                for v in basis:
                    r = reduce(xor, (a[i] for i in range(6) if v >> i & 1))
                    restricted.append(sum((((r&w).bit_count() & 1)<<i)
                                          for i,w in enumerate(basis)))
                a = restricted
            works = rank(a) <= 2*(k//2)
            check(not previous or works)
            previous = works
            counts[k] += works
            zero[k] += works and edges == 0
    check(counts == [1,32,652,4992,18880,32768])
    check(zero == [1]*6)
    print("F12 distinct masks by coordinate count", counts)


def complete_graph(exps):
    ps = FACTORS[12]
    check(len(ps) == 6 and all(odd_sign(3,p) == 1 for p in ps))
    M, tab = prepare(12, ps)
    P = (1 << 4096) + 1
    R, rem = divmod(P, M)
    check(rem == 0 and gcd(M, R) == 1)
    original = [sign_word(BLOCK[0], p) for p in ps]
    f = reduce(xor, original)
    check(f == 18)
    g0 = gram(original)
    seen = set()
    for edges in range(1 << 15):
        g = g0.copy()
        for a, (i,j) in enumerate(EDGES):
            if edges >> a & 1:
                g[i] ^= 1 << j
                g[j] ^= 1 << i
        words = factor(g) if edges else original
        check(reduce(xor, words) == f)
        c = sum(table[w] for table, w in zip(tab, words)) % M
        check((c == 0) == (edges == 0))
        seen.add(c)
        z = 27 + ((R*c) << 39)
        path, exponents = prefix(z)
        check(exponents == exps and path[23] == BLOCK[0] + BASE*R*c)
        check(all(path[23] % p == local(p)[w] for p,w in zip(ps, words)))
    check(len(seen) == 1 << 15)
    print("F12 parity", f, "all edge switches", len(seen))

    # Set z_23 to -1 on the entire cofactor and give the six primes
    # the six distinct singleton words, producing a K6 top table.
    v = -1 + R*sum((local(p)[1 << i]+1)*pow(P//p, -1, p)*(M//p)
                   for i,p in enumerate(ps))
    a = (v-BLOCK[0])*pow(BASE, -1, P) % P
    path, exponents = prefix(27 + (a << 39))
    check(exponents == exps and all((s+1) % R == 0 for s in path[23:]))
    check(all(sign_word(path[23] % p, p) == 1 << i for i,p in enumerate(ps)))
    check([path[23] % p for p in ps] == [3, 13, 23, 8, 4, 319])
    print("F12 singleton local residues", [path[23] % p for p in ps])


if __name__ == "__main__":
    points, exps = prefix(27)
    check(tuple(points[23:]) == BLOCK and sum(exps[:23]) == 33 and sum(exps) == 38)
    facts = certificate_run()
    certify()
    two_axes({**facts, **FACTORS})
    three_axes()
    hierarchy()
    complete_graph(exps)
