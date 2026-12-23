"""Finite probes for the binary interaction sieve. No analytic cutoffs are inferred."""
from functools import lru_cache
from itertools import combinations
from math import gcd
from chan_pak_uniform_window import f, lower
from chan_pak_p23_candidates import prime


def joint(u):
    assert u & 1
    p = 38+27*u+11*f(u)
    b = 60+71*u+23*f(u)
    assert 23*p-11*b == 214-160*u
    return p, b, b+2


def direct(u, core, q):
    digits = list(map(int, bin(u)[2:]))
    k = len(digits)
    n = k+len(core)
    rows = [(1 << n)-(2 << i) for i in range(k)] + [x << k for x in core] + [0]
    for i in range(n):
        apex_wins = digits[i] if i < k else 1-((q >> (i-k)) & 1)
        if apex_wins:
            rows[n] |= 1 << i
        else:
            rows[i] |= 1 << n
    assert all(((rows[i] >> j) ^ (rows[j] >> i)) & 1
               for i, j in combinations(range(n+1), 2))

    @lru_cache(None)
    def complete(tail, todo):
        if not todo:
            return 1
        moves = rows[tail] & todo
        total = 0
        while moves:
            bit = moves & -moves
            total += complete(bit.bit_length()-1, todo ^ bit)
            moves -= bit
        return total

    h = sum(complete(i, (1 << (n+1))-1-(1 << i)) for i in range(n+1))
    complete.cache_clear()
    return h


def mixed(g, i, j):
    return g((1 << i)+(1 << j))-g(1 << i)-g(1 << j)+g(0)


def carry_test():
    # Compare mixed differences and eliminate forward terms for all positions.
    D = 1 << 16
    block = lambda v: lower(3*D+v, 7*D-1-v)
    for i, j in combinations(range(16), 2):
        d = j-i
        price = -(2**(d-1)+(d == 1))
        assert mixed(f, i, j) == price
        assert mixed(block, i, j) == 58*price-2560*(1 << (i+j))
    for q in range(5, 130, 2):
        for i in range(15):
            for j in range(16):
                if j <= i-2 or j >= i+3:
                    z = 2*mixed(block, i, j)-mixed(block, i+1, j)
                    assert z % q == (0 if j < i else -3*58*2**(j-i-2)) % q
    for i in range(1, 13, 3):
        for j in range(0, 16, 3):
            z = 8*mixed(f, i, j)-mixed(f, i+3, j)
            assert (z+8*(j == i-1)-(j == i+2)) % 3 == 0
    # The local densities for the three simultaneous conditions.
    for ell in range(3, 100, 2):
        if not prime(ell):
            continue
        if ell in (3, 5, 7, 11, 23):
            assert gcd(146*344*346, ell) == 1
            continue
        count = sum((38+27*u+11*t)*(60+71*u+23*t)*(62+71*u+23*t) % ell == 0
                    for u in range(ell) for t in range(ell))
        assert count == 3*ell-2


def run():
    carry_test()
    hits = [(u, joint(u)) for u in range(1, 20000, 2) if all(map(prime, joint(u)))]
    assert len(hits) == 15 and hits[0] == (1501, (44987, 115877, 115879))
    u, (p, b, upper) = hits[0]
    assert direct(u, (24, 1, 3, 6, 14), 2) == p
    assert direct(u, (92, 117, 24, 82, 32, 13, 52), 4) == 7*p
    core = [126, 28, 80, 20, 64, 30, 42]
    assert direct(u, core, 33) == b
    core[3] ^= 1 << 6
    core[6] ^= 1 << 3
    assert direct(u, core, 33) == upper
    print(len(hits), "prime triples. Direct path counts", p, 7*p, b, upper)


if __name__ == "__main__":
    run()
