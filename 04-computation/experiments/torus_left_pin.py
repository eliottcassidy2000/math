"""Left-port certificates for torus-left-pin.md. No tiling counts.

The largest scan takes about 15 seconds on one Apple M2 core.
PARI/GP validates the five ordinary prime factors of 4V-b1.
"""
from collections import Counter
from functools import reduce
from itertools import product
from math import gcd, prod
from subprocess import run

from torus_curved_prefix import C, FULL, RAW, WRAP, K, Q, join, port, word
from torus_exterior_hits import address


def instance():
    # Same four initial bits, interior pair and neutral letters as threshold().
    rows = {}
    high = C[:-1]+(42,)
    init = word(76, 38381833163542431939262)
    u, v, w = word(76, 37863517286160830006974), word(38, 137510028426), word(42, 2199178150376)
    for tags in product(range(2), repeat=4):
        prefix = reduce(join, [init, RAW[tags[0]]]+[WRAP[j] for j in tags[1:]]
                        +[FULL]*4+[word(1, 1)])
        for i, j in product(range(2), repeat=2):
            for n in range(29):
                bank = [C]*(28-n)+[high]*n
                rows[tags, i, j, n] = port(prefix, u, RAW[i], v, RAW[j], *bank, w)
    b0, V = rows[(1, 0, 1, 1), 0, 1, 14]
    assert len(set(rows.values())) == len(rows) == 1856
    assert all(0 < b <= V and v0 == V for b, v0 in rows.values())
    b1 = b0-2*K*65**8
    words = 'BABJJ JBAJB BAJBJ AJBBJ BJBJA JBAJB JJBBA BBAJJ'.split()
    h, u = port(word(76, 38401008467046432755390))
    x = address(words)
    D = 2*h+6*u
    H = h+2*u+2*D*x
    a, c = Q**8*D-H, 2*H
    p1 = a*b1+2*c*V
    p0 = a*b0+2*c*V
    assert gcd(a, 2*c) == gcd(a, 2*D) == 1
    assert 0 < a <= c and 0 < b1 < V
    assert p0 % 864 == 167 and p1 % 864 == 113
    print("digits, original x mod 6561", len(str(p1)), x % 6561)
    return a, c, b0, b1, p0, p1, D, V, [b for b, _ in rows.values()]


def prime_checks(primes):
    gp = run(['gp', '-q', '-f', '-s', '256M'],
             input=''.join(f'print(isprime({p}))\n' for p in primes),
             text=True, capture_output=True, check=True)
    assert not gp.stderr and gp.stdout.split() == ['1']*len(primes), gp.stderr


def fixed_seed(a, b1, p1, D, V):
    # Even simultaneous changes inside this box cannot change the left port.
    T = Q**8*D
    N = 4*V-b1
    radius = (6*D*N-1)//(14*T)
    print("open-shell integer radius in both coordinates", radius)
    assert 10**70 < radius < a
    assert 4*Q**7*D*(V+radius) < p1 < 7*p1 < 4*Q**9*D*(V-radius)//3
    assert 3*p1 > 4*T*(V+radius) and p1 < 4*T*(V-radius)
    assert 7*p1 > 4*T*(V+radius)
    assert 14*T*radius < 6*D*N
    # Factor data are just certificate inputs. No factorization of a is needed.
    small = (5, 227, 5749, 1060057875119321030258491169)
    large, rem = divmod(N, prod(small))
    assert rem == 0 and len(str(large)) == 169 and large > T
    primes = small+(large,)
    assert len(set(primes)) == len(primes)
    prime_checks(primes)
    print("certified prime factors of 4V-b1", *primes)
    total = 0
    divisors = []
    for bits in product(range(2), repeat=len(small)):
        v = prod(s**b for s, b in zip(small, bits))
        lo, hi = (3*V*v+N-1)//N, (4*V*v-1)//N
        values = range(lo+(v-lo) % (2*D), hi+1, 2*D)
        total += len(values)
        divisors.extend((u, v) for u in values if a % u == 0)
    print("ratio candidates, surviving numerator-denominator pairs", total, divisors)
    assert total == 40506670 and divisors == [(1, 1)]


def all_left(a, c, b0, p0, p1, V, rows):
    near = {b0+j*26*65**37 for j in range(-16, 15)}
    assert len(near.intersection(rows)) == 29
    rows = sorted(near.union(rows))
    assert len(rows) == 1858
    hist = Counter(gcd(b, 2*V) for b in rows)
    print("right gcd histogram", sorted(hist.items()))
    assert hist == {1: 1807, 41: 48, 443: 3}
    for tag, target in [('p0', p0), ('7p0', 7*p0), ('p1', p1), ('7p1', 7*p1)]:
        hits = []
        ratios = []
        for b in rows:
            g = gcd(b, 2*V)
            if target % g:
                continue
            assert g == 1
            amin = target*pow(b, -1, 2*V) % (2*V)
            assert 0 < amin < 2*V
            assert (amin+2*V)*b > target
            if amin*b < target:
                cmin = (target-amin*b)//(2*V)
                assert amin*b+2*cmin*V == target
                hits.append((amin, cmin, b))
            else:
                ratios.append(amin*b//target)
        expected = {'p0': [(a, c, b0)], '7p0': [(7*a, 7*c, b0)]}.get(tag, [])
        assert hits == expected and min(ratios) > 10**39
        print(tag, "positive left hits, minimum floor overshoot among failed units",
              len(hits), min(ratios))


if __name__ == '__main__':
    a, c, b0, b1, p0, p1, D, V, rows = instance()
    all_left(a, c, b0, p0, p1, V, rows)
    fixed_seed(a, b1, p1, D, V)
