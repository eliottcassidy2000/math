"""Two elementary parity correspondences and a dyadic orbit-length census."""

from collections import Counter
from itertools import product, permutations
from math import isqrt


def check(test):
    if not test:
        raise ArithmeticError("failed exact test")


def table(k):
    a, b, c, x, y = k
    return a ^ b ^ c ^ (x & y)


def prime_rows(limit):
    keep = bytearray([1]) * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if keep[p]:
            keep[p*p::p] = bytes((limit-p*p)//p+1)
    ps = [i for i in range(3, limit+1, 2) if keep[i]]
    return zip(ps, ps[1:], ps[2:], ps[3:])


def prime_by_division(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def gate(a, b, d):
    r, c = abs(a-b), abs(b-d)
    if c & 1 or not r or not c or r == c:
        return None
    signs = (int(a < b), int(b < d), int(r < c))
    bits = (a >> 1 & 1, b >> 1 & 1, c >> 1 & 1,
            (a ^ b) & 1, (b & 1) ^ signs[0] ^ signs[2])
    check(table(bits) == abs(r-c) >> 1 & 1)
    return signs, bits


def prime_test():
    found, accepted = {}, 0
    for ps in prime_rows(1000000):
        key = gate(*[(b-a)//2 for a, b in zip(ps, ps[1:])])
        if key:
            found.setdefault(key, ps)
            accepted += 1
    check(len(found) == 256)
    for ps in found.values():
        check([i for i in range(ps[0], ps[-1]+1) if prime_by_division(i)] == list(ps))
    check(list(found.values())[-1] == (989663, 989671, 989687, 989719))
    print("prime windows passing filters", accepted)
    for s in product(range(2), repeat=3):
        last = max(found[s, b][-1] for b in product(range(2), repeat=5))
        print("signs", s, "all words first covered by", last)
    # A missing last-comparison bit changes the prediction.
    check(any(k and table(k[1]) != ((abs(abs(a-b)-abs(b-d)) >> 1) & 1) ^ k[1][3]
              for a, b, d in product(range(1, 8), repeat=3)
              if (k := gate(a, b, d)) and k[0][2]))


def tournaments():
    for a, b in product(range(1, 16, 2), repeat=2):
        x, y = a >> 1 ^ a >> 2, b >> 1 ^ b >> 2
        check(((a*b ^ a ^ b) >> 3) & 1 == (x & y & 1))
    # Direct walk enumeration on one triangle. Ordinal joins force block order.
    h = sum(all((j-i) % 3 == 1 for i, j in zip(p, p[1:]))
            for p in permutations(range(3)))
    check(h == 3)
    for k in product(range(2), repeat=5):
        a, b, c, x, y = k
        count = h**(x+2*a)*h**(y+2*b)*h**(2*c)
        check((count >> 3) & 1 == table(k))
    print("Hamiltonian bit tests", 32)


def necklace_test(m):
    mask = (1 << m)-1

    def rot(x):
        return (x >> 1) | ((x & 1) << (m-1))

    def canonical(x):
        z = x
        for _ in range(m-1):
            x = rot(x)
            z = min(x, z)
        return z

    outputs = {}
    for x in range(1 << m):
        if x.bit_count() % 2 == 0 or canonical(x) != x:
            continue
        u = x
        for step in range(1, m+1):
            y = canonical(u ^ rot(u))
            if u > canonical(u ^ mask):
                check(y not in outputs)
                outputs[y] = step
                break
            u = y
        else:
            raise ArithmeticError("unterminated path")
    counts = Counter(outputs.values())
    expected = {m: 1}
    h = m
    while h > 1:
        for q in range(1, h//2):
            expected[m-h+q] = (1 << (h-q-1))//h
        h //= 2
    check(counts == expected)
    # Independent target test via weight in one primitive period.
    targets = set()
    for x in range(1 << m):
        if x != canonical(x):
            continue
        h, z = 1, rot(x)
        while z != x:
            h, z = h+1, rot(z)
        if (x & ((1 << h)-1)).bit_count() % 2 == 0:
            targets.add(x)
    check(targets == set(outputs))
    print("dyadic length", m, "steps and frequencies", sorted(counts.items()))


if __name__ == "__main__":
    prime_test()
    tournaments()
    for length in (1, 2, 4, 8, 16):
        necklace_test(length)
