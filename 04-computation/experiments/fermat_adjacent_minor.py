"""Tame-symbol kernel of the rational neighbor tests. Exact binary elimination."""
from fractions import Fraction
from math import isqrt


def check(condition):
    if not condition:
        raise AssertionError("failed rational neighbor test")


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def bounds():
    available = [i for i in range(5, 20001) if i % 24 != 1 and prime(i)]
    check(len(available) >= 1024 and available[39] <= 300)
    for i, t in enumerate(available[:1024], 1):
        check(t < 2**(i+6))  # e > 2
    check(2**(32-7) > 8*33**2)
    check(40*9 < 500 and 300 < 2**9)
    check(3*128*Fraction(1181+85, 2**40) < Fraction(1, 10**5))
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

    def condition(a, b):
        # B(a/b, 1+a/b) in symmetric upper-triangle coordinates
        vector = 0
        for i in bits(points[a] ^ points[b]):
            for j in bits(points[a+b] ^ points[b]):
                vector ^= slot(i, j)
        return vector

    rows, local = {}, {}
    for i, p in enumerate(labels):
        insert(rows, condition(p, 1))
        insert(rows, condition(1, p))
        for a in range(1, p):
            insert(rows, condition(a, p-a))
        if p % 24 == 1:
            local[p] = 0
        forms = {}
        for t in local:
            idx = labels.index(t)
            tau = sum(slot(idx, j) for j, u in enumerate(labels[:i+1])
                      if pow(u, (t-1)//2, t)==t-1)
            check(all((row & tau).bit_count()%2 == 0 for row in rows.values()))
            check(insert(forms, tau))
        check(len(rows)+len(forms)==(i+1)*(i+2)//2)
    print("maximum, dimension, local primes", limit, len(forms), list(local))


if __name__ == "__main__":
    bounds()
    classify(241)
