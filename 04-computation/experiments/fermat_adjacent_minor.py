"""Kernels of rational and integer neighbor tests. Exact binary elimination."""
from fractions import Fraction
from math import isqrt


def check(condition):
    if not condition:
        raise AssertionError("failed neighbor test")


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def bounds():
    available = [i for i in range(5, 20001) if i % 24 != 1 and prime(i)]
    check(len(available) >= 1024 and available[39] <= 300)
    for i, t in enumerate(available[:1024], 1):
        check(t < 2**(i+6))  # e > 2
    check(2**(32-7) > 8*33**2)
    check(40*9 < 500 and 300 < 2**9)
    check(3*128*Fraction(1181+85, 2**40) < Fraction(1, 10**6))
    print("unselected supply", len(available), available[39], available[1023])


def insert(rows, value):
    while value:
        i = value.bit_length()-1
        if i not in rows:
            rows[i] = value
            return True
        value ^= rows[i]
    return False


def classify(limit):
    labels = [p for p in range(5, limit+1) if prime(p)]
    points = [0]*(limit+2)
    for i, p in enumerate(labels):
        power = p
        while power <= limit+1:
            for j in range(power, limit+2, power):
                points[j] ^= 1 << i
            power *= p

    def slot(i, j):
        if i < j:
            i, j = j, i
        return 1 << (i*(i+1)//2 + j)

    def bits(n):
        while n:
            yield (n & -n).bit_length()-1
            n &= n-1

    def ordered(i, j):
        return 1 << (i*len(labels) + j)

    def condition(a, b, position=slot):
        # B(a/b, 1+a/b). Factors of 2 are invisible.
        c = a+b
        if c > limit+1:
            check(c % 2 == 0)
            c //= 2
        vector = 0
        for i in bits(points[a] ^ points[b]):
            for j in bits(points[c] ^ points[b]):
                vector ^= position(i, j)
        return vector

    rows, local, integer, directed = {}, {}, {}, {}
    for i, p in enumerate(labels):
        base = [(p, 1), (1, p)] + [(a, p-a) for a in range(1, p)]
        for a, b in base:
            insert(rows, condition(a, b))
            insert(directed, condition(a, b, ordered))
        for a in range(3, p, 2):
            insert(directed, condition(a, p, ordered))
        for a in range(1, p):
            b = (-pow(a, -1, p)) % p
            for u, shift in [(a*b, 1), ((p-a)*b, -1)]:
                check(u < p*p and (u+shift) % p == 0)
                c = (u+shift)//p
                if c == 0:
                    continue
                check(c < p)
                w = a if shift == 1 else p-a
                vector = 0
                for j in bits(points[w]^points[b]):
                    for k in bits(points[p]^points[c]):
                        vector ^= slot(j, k)
                insert(integer, vector)
        if p % 24 == 1:
            local[p] = 0
        forms = {}
        for t in local:
            idx = labels.index(t)
            support = [j for j, u in enumerate(labels[:i+1])
                       if pow(u, (t-1)//2, t) == t-1]
            tau = sum(slot(idx, j) for j in support)
            full = sum(ordered(idx, j) + ordered(j, idx) for j in support)
            check(all((row & full).bit_count()%2 == 0 for row in directed.values()))
            check(all((row & tau).bit_count()%2 == 0 for row in rows.values()))
            check(all((row & tau).bit_count()%2 == 0 for row in integer.values()))
            check(insert(forms, tau))
        check(len(integer)+len(forms) == i*(i+1)//2)
        diagonals = sum(slot(j, j) for j in range(i+1))
        check(all((row & diagonals) == 0 for row in integer.values()))
        check(len(rows)+len(forms) == (i+1)*(i+2)//2)
        check(len(directed)+len(forms) == (i+1)**2)
    print("ordered positive rational constraint rank", len(directed))
    print("integer constraint rank", len(integer))
    print("maximum, dimension, local primes", limit, len(forms), list(local))


if __name__ == "__main__":
    bounds()
    classify(241)
