"""Integer certificates for torus-ramanujan-scales.md. No tournament counts."""
from fractions import Fraction
from itertools import permutations
from math import factorial, gcd, isqrt, prod

N = 293318625600
M = 6983776800
P = 1597
R = 621775
Q = 25366448111847648


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


primes = [n for n in range(2, 48) if prime(n)]


def candidates(limit):
    assert prod(primes) > limit

    def visit(x, tau, sigma, exponents, last):
        yield x, tau, sigma, exponents
        p = primes[len(exponents)]
        t = 1
        for k in range(1, last + 1):
            x *= p
            if x > limit:
                return
            t = t * p + 1
            yield from visit(x, tau * (k + 1), sigma * t, exponents + (k,), k)

    return sorted(visit(1, 1, 1, (), limit.bit_length()))


def records():
    h, s, box = {}, {}, {}
    high, abundance = 0, 0
    seq = candidates(46 * M)
    for x, d, sigma, profile in seq:
        ratio = Fraction(sigma, x)
        box[x] = d, ratio, profile
        if d > high:
            h[x], high = len(h) + 1, d
        if ratio > abundance:
            s[x], abundance = len(s) + 1, ratio
    print("compressed universe", len(seq), "bound", 46 * M)
    assert len(seq) == 3609 and list(h)[:19] == list(s)[:19]
    assert list(h)[19] != list(s)[19]
    assert next(x for x in h if box[x][0] >= 5040) == N
    assert box[N][0] == 5040 and (h[5040], h[55440], h[N]) == (19, 28, 91)
    assert s[5040] == 19 and s[55440] == 24 and N not in s
    print("number HCN SA tau sigma/n")
    for x in [5040, 55440, 720720, M, 2*M, 7*M, 21*M, 23*M, N, 46*M]:
        print(x, h[x], s.get(x, "-"), *box[x][:2])
    assert 1 + 3 * h[5040] * h[55440] == P and prime(P)
    assert box[55440][0] == 4 * 5 * 6 == factorial(5) == 15 * 16 // 2
    assert 2 * 28 == sum(i for i in range(1, 29) if 28 % i == 0)
    assert N == 42 * M and N == 28 * 208 * 81 * R
    assert box[N][1] / box[M][1] == Fraction(291973, 282240)
    assert box[23*M][1] > box[N][1] > (box[M][1]*Fraction(30,29))
    print("N abundance / (29 M) abundance", box[N][1] / (box[M][1]*Fraction(30,29)))
    assert box[N][1] / (box[M][1]*Fraction(30,29)) == 1 + Fraction(17, 8467200)

    # Epsilon witnesses in units of 1/10000 for the strict maxima.
    steps = [2,3,2,5,2,3,7,2,11,13,2,3,5,17,19,2,23]
    numerators = [8155,6079,5078,4229,3921,3626,3391,3055,2797,
                  2666,2624,2569,2483,2400,2289,2217,2147]
    assert len(steps) == len(numerators) and prod(steps) == 46*M
    x, maxima = 1, []
    for step, r in zip(steps, numerators):
        x *= step
        profile = box[x][2]
        for p, k in zip(primes, profile + (0,)):
            if k:
                assert (k+1)**10000 > k**10000 * p**r
            assert (k+2)**10000 < (k+1)**10000 * p**r
        maxima.append(x)
    print("superior from 2", *maxima)


def clocks():
    def encode(a, b, c):
        return 2**b * 3**(c % 3) * 5**(c % 2) * 7**(a % 2) * 11**(a // 2)
    seen = set()
    for parity in range(2):
        cycle = [encode((t + parity) % 4, t % 5, t % 6) for t in range(60)]
        strip = [n//gcd(n, 11) for n in cycle]
        assert strip[:30] == strip[30:] and len(set(strip)) == 30
        assert all(55440 % n == 0 for n in cycle)
        seen.update(cycle)
    assert len(seen) == 120
    print("diagonal periods 60 and 30, two cycles each")


def digits():
    letters = dict(A=(28, 78), B=(30, 82), J=(81152, 219922))
    def coefficient(word):
        b, q = 0, 1
        for c in word:
            v, t = letters[c]
            b, q = b + q*v, q*t
        assert q == Q and b % 14 == 0
        return b // 2

    d = {w: coefficient(w) for w in sorted({''.join(t) for t in permutations('ABBJJ')})}
    assert d["ABBJJ"] - d["BABJJ"] == 21
    assert Q % 3 == 0 and Q % 9 != 0 and Q % 208 == 0
    assert gcd(Q, R*P) == 1 and gcd(N, 84 * Q**3) == N//R
    assert len(set(d.values())) == 30
    assert all(sum(t % 3 == a for t in d.values()) == 10 for a in range(3))
    first = sorted(t//7 % 208 for t in d.values() if t % 3 == 2)
    assert len(set(first)) == 10
    print("first digit y mod 208", *first)
    print("support sizes mod N and N P^2", 10*R, 10*R*P**2)


def span(m, count):
    # Cyclic bitset of all sums of a subset of 1,Q,...,Q^(count-1).
    bits, mask = 1, (1 << m) - 1
    for i in range(count):
        a = pow(Q, i, m)
        before = bits
        bits |= ((bits << a) & mask) | (bits >> (m-a))
    assert bits == mask and before != mask
    print("modulus", m, "coverage", count-1, bin(before).count("1"), count, m)
    return bin(before).count("1")


def switches():
    assert span(P, 13) == 1581
    assert span(R, 23) == 621139
    a = 1 + Q**20 + Q**37
    b = 1 + Q**47 + Q**73 + Q**99
    assert a % (P*P) == 463 * P
    assert b % (P*P) == 0 and b % R == 19093 and gcd(b, R) == 1
    # All three groups of supports are relative to the first free block.
    stages = [(73, (0,), 13), (0, (0,20,37), 13), (50, (0,47,73,99), 23)]
    used = set()
    for start, offsets, length in stages:
        for i in range(length):
            sites = [start+i+v for v in offsets]
            assert used.isdisjoint(sites)
            used.update(sites)
    assert len(used) == 144 and max(used) == 171
    print("simultaneous switch sites", len(used), "width", max(used)+1)
    print("A/P mod P", a//P % P, "B mod R", b % R)


if __name__ == "__main__":
    records()
    clocks()
    digits()
    switches()
