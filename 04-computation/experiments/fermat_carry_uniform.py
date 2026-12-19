"""Exact checks for the uniform dyadic-shift variance bound. No large orbit assumed."""
from collections import deque
from fractions import Fraction
from math import gcd
from random import Random
from fermat_carry_correlation import corr, sign


def check(x):
    if not x:
        raise ArithmeticError("uniform carry control")


def bound(w):
    return Fraction(1, 1 << max(w//3-1, 0))


def constants():
    # Mean and second moment of h with mass 2^(1-h), h>=2, by h=2 or 1+h'.
    mean = Fraction(3)
    second = Fraction(11)
    check(2*mean == 2+(1+mean))
    check(2*second == 4+1+2*mean+second)
    check(1 + 24*(9*second-6*mean+1) == 1969)
    thick = [4*w*w*((w+1)*bound(w)+Fraction(16*w, 1 << w))
             for w in range(1, 15)]
    check(max(thick) == thick[10] == Fraction(47795, 32))
    check(max(thick) < 1500 and 1969+1500 < 2*42*42)
    check(15**3 < 2*12**3)
    check(44*6*2**64 < 270*(2**64-14))
    # log k < 33 at k=2^33, and sqrt(k)>92000.
    check(92000**2 < 2**33)
    check(Fraction(135, 92000)+Fraction(34, 2**34) < Fraction(15, 10000))


def support(x, p):
    # Support for twice the residue, a common rotation in all distance tests.
    return (x-1) ^ (3*x % p-1) if x else 0


def direct(k):
    q = 1 << k
    p = q+1
    powers = [pow(2, j, p) for j in range(2*k)]
    f = [sign(x) for x in range(p)]
    dist = [-1]*p
    dist[0] = 0
    queue = deque([0])
    while queue:
        x = queue.popleft()
        check(dist[x] == support(x, p).bit_count())
        for r in powers:
            y = (x+r) % p
            if dist[y] < 0:
                dist[y] = dist[x]+1
                queue.append(y)
    for a in range(1, p):
        g = [f[(a*x+19) % p] for x in range(p)]
        c = sum(g[x]*g[(x+1) % p] for x in range(p))
        check(c == corr(k, a))
        # Direct norm vs the lag formula, in integer arithmetic.
        norm = sum(sum(g[(x+t) % p] for t in powers)**2 for x in range(p))
        check(norm == 2*k*sum(corr(k, a*(t-1)) for t in powers))
        if a in powers:
            check(abs(sum(f[x]*f[a*x % p] for x in range(p))) == q)
        else:
            check(abs(sum(f[x]*f[a*x % p] for x in range(p))) < q)


def check_lags(k, examples):
    q = 1 << k
    p = q+1
    values = [corr(k, a) for a in range(p)] if k <= 16 else None
    def value(x):
        return values[x] if values else corr(k, x)
    # Check the circular minimum separation by cumulative neighborhoods.
    count = near = 0
    for a in examples:
        s = support(a, p)
        w = s.bit_count()
        ca = value(a)
        check(w >= 1 and s & ((s << 1) % (q-1)) == 0)
        freqs = [0]*w
        low = high = 0
        rotated = s
        power = a
        for j in range(2*k):
            lag = (power-a) % p
            cost = support(lag, p).bit_count()
            c = value(lag)
            check(abs(c)*(1 << max(cost//3-1, 0)) <= q)
            if cost < w:
                freqs[cost] += 1
                low += abs(c)
                near += int(j != 0)
            else:
                high += max(q*c-ca*ca, 0)
            zone = s
            gap = 0
            while not rotated & zone:
                zone |= ((zone << 1) % (q-1)) | (zone >> 1) | ((zone & 1) << (k-1))
                gap += 1
            check((abs(q*c-ca*ca) << gap) <= 16*w*q*q)
            if gap >= 2:
                check(cost == 2*w)
            rotated = (rotated << 1) % (q-1)
            power = (2*power) % p
        population = 0
        for t, size in enumerate(freqs):
            population += size
            check(population <= 1+24*t*t)
        check(low <= 1969*q and high < 1500*q*q)
        count += 1
    print("width, multipliers, nonzero indices below initial weight", k, count, near)


def prescribed(n):
    k = 1 << n
    q = 1 << k
    p = q+1
    j = 1 + (1 << (k//2))
    x = 3
    for _ in range(k-n-2):
        x = x*x % p
    check(x == pow(3, q//(4*k), p))
    a = x*pow(j, -1, p) % p
    w = support(a, p).bit_count()
    check((w == 1) == (n <= 4))
    return a


if __name__ == "__main__":
    constants()
    direct(8)
    rng = Random(90427)
    for n in range(3, 10):
        k = 1 << n
        q = 1 << k
        p = q+1
        target = prescribed(n)
        if k <= 16:
            examples = range(1, p)
        else:
            examples = {target, 1, 3, 13, 1+(1 << (k//2)), 1+(1 << (k//4)),
                        pow(3, -1, p), q//3, q//5}
            examples.update(rng.randrange(1, p) for _ in range(6))
            examples.update(q//((1 << t)-1) for t in (3, 5, 7))
            if n == 5:
                examples.update([641, 6700417])
                check(gcd(641, p) == 641)
        check_lags(k, examples)
