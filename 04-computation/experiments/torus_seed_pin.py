"""Recover a deletion register without fixing the rooted seed.

Exact guard test for torus-seed-pin.md. The alphabet table counts only
endpoint incidences. The rest uses projections and integer inequalities.
"""
from collections import Counter
from math import gcd

from torus_fixed_spectrum import B0, V, K, alphabet

M = 2**76
BOUND = 169418071724914579
RADIUS = 2**260
TARGET = B0 - 2*K*65**8
W = 13*65**38
CUT = 24


def recover():
    assert gcd(B0, V) == gcd(TARGET, V) == gcd(65, 2*K) == 1
    assert V.bit_length() == 671 and V % 2
    assert BOUND < 2**58
    assert BOUND**8 * (V//M)**5 < 2**(431*8)
    p, rem = divmod(M*B0, V)
    assert min(rem, V-rem) > M*(2**(25+431)+RADIUS)
    q = int(f"{M-1-p:076b}"[::-1], 2)
    residue = V * pow(1+q, -1, M) % M
    assert q == 38381833163542431939262 and residue == W % M
    print("prefix P, Q, deletion class", p, q, residue)

    # Pool both 23-families using their smaller two-cover factor.
    assert M*976**60 > V and M*272**74 > V
    step = pow(5, -1, M)
    best, n, matches = (M,), 0, set()
    for w in range(60):
        for u in range(74):
            f = M*976**w*272**u
            if f > V:
                break
            for v in range(1+((V//f).bit_length()-1)//8):
                limit = ((V//(f << (8*v))).bit_length()-1)//5
                g = 65**w*23**u*19**v
                a = residue*pow(g, -1, M) % M
                for x in range(limit+1):
                    n += 1
                    if a*g != W:
                        if a < best[0]:
                            best = (a, w, u, v, x)
                    elif a < BOUND:
                        assert u == v == 0
                        matches.add((w, x))
                    g *= 5
                    a = a*step % M
    print("pooled inventories, first alternative (seed,w,u,v,x)", n, best)
    assert n == 1791327 and best == (BOUND, 1, 1, 20, 78)
    print("remaining inventories, minimum number of 65s", len(matches), min(matches)[0])
    assert len(matches) == 76 and min(matches)[0] == CUT
    return p, q, sorted(matches)


def main():
    p0, q0, possibilities = recover()
    letters = alphabet()
    assert all(g**8 <= f**5 and f <= 16*g for g, f in letters)
    counts, leaves = Counter(), Counter()

    def visit(f, g, p, q, w, x):
        if w == CUT:
            leaves[f, g, p, q, x] += 1
            return
        for r, m in ((1, 2), (5, 32), (65, 976)):
            j, k = w+(r == 65), x+(r == 5)
            ff, gg = f*m, g*r
            if not any(a >= j and b >= k and ff*976**(a-j)*32**(b-k) <= V
                       for a, b in possibilities):
                continue
            z, rem = divmod(W, gg)
            assert not rem
            t, rem = divmod(V-z*(gg+q*r), f)
            assert not rem
            y = t*pow(z, -1, m) % m
            qq = q*r+f*y
            assert (V-z*(gg+qq)) % ff == 0
            for start in letters[r, m].get(y, ()):
                pp = p*m+g*start
                eps = ff*(2**25*W+RADIUS)
                if -eps <= ff*B0-pp*V <= gg*V+eps:
                    counts[r] += 1
                    visit(ff, gg, pp, qq, j, k)

    visit(M, 1, p0, q0, 0, 0)
    print("accepted edges by ordinary factor", sorted(counts.items()))
    print("surviving prefixes, distinct projections", sum(leaves.values()), len(leaves))
    assert len(leaves) == 1 and sum(leaves.values()) == 48
    f, g, p, q, x = next(iter(leaves))
    assert x == 0 and g == 65**CUT and (W//g) % 65 == 0
    assert gcd(f, 65) == 1 and (f*B0-p*V) % 65**(CUT-1) == 0
    mod = 65**(CUT-1)
    least = (p*V*pow(f, -1, mod)-TARGET)*pow(2*K, -1, mod) % mod
    print("modulus, forced residue of normalized error", mod, least)
    assert least == 65**8 and 2*least < mod and 4*K*least < RADIUS


if __name__ == "__main__":
    main()
