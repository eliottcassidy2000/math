"""Finite checks of the packed complementary-suffix wheel. Standard Python 3."""
from math import gcd
from random import Random


def require(test):
    if not test:
        raise AssertionError("packed wheel check failed")


def fmod(x, mod):
    """Literal high-to-low f(2u+d) recursion, reduced at each step."""
    p = value = 0
    for bit in bin(x)[2:]:
        if bit == '0':
            value = (value + p + (p & 1)) % mod
        p = (2*p + int(bit)) % (2*mod)
    return value


def height(a, b, mod):
    return (111 + 1280*a*b + 287*a + 353*b
            + 29*(fmod(a, mod)+fmod(b, mod)+(a & 1)+(b & 1))) % mod


# Each tuple contains one row's signed digit changes (offset, coefficient).
PATTERN = (((0, -1),), ((0, 1),), ((0, 1), (1, -1)), ((0, -1), (1, 1)),
           ((0, 1), (1, -1)), ((0, -1), (1, 1)))


def stack(d, p, distances, bits):
    """One six-row stack plus the complementary-settings copy."""
    word = (1 << p) | (1 << (p+8*d))
    for ell, bit in zip(distances, bits):
        j = p-ell
        for row, changes in enumerate(PATTERN):
            for offset, sign in changes:
                copy = int(bit != int(sign > 0))
                word |= 1 << ((row+6*copy)*d+j+offset)
    return word


def params(M):
    e = (M & -M).bit_length()-1
    m = M >> e
    g = gcd(348, M)
    z = M // g
    n = (z-1).bit_length()
    d = 2*e+n+12
    d += d % 2
    while pow(2, d, m) != 1 % m:
        d += 2
    return e, m, g, z, n, d, e+n+5, 40*d+7


def suffix(M, tail=0, adj=0, digit=0):
    e, m, g, z, n, d, p, K = params(M)
    pos, v = 5, tail
    for i in range(2):
        v |= 1 << (pos + p + 1)
        v |= 1 << (pos + p + d*int(i < adj))
        pos += 2*d
    for lane in range(3):
        ds = [ell for ell in range(3, n+3) if ell % 3 == lane]
        bits = [(digit >> (ell-3)) & 1 for ell in ds]
        v |= stack(d, p, ds, bits) << pos
        pos += 12*d
    require(pos+2 == K and v.bit_length() <= K-2)
    return v


def compile_cell(M, R, s, a0):
    """Return a,b, with a in [a0, a0+30P), assuming the note's sum conditions."""
    e, m, g, z, n, d, p, K = params(M)
    P = 1 << K
    require((M % 2 or R % 2) and s % P == P-1 and 1 <= a0 <= s-30*P)
    u = (a0+P-1)//P
    if M % 29 == 0:
        require((111+353*s-R) % 29 == 0)
        u += (-suffix(M)*pow(P, -1, 29)-u) % 29
    a = u*P+suffix(M)
    residue = height(a, s-a, M)
    tail = 29 if e >= 2 and (residue-R) % 4 else 0
    if tail:
        residue = height(a+tail, s-a-tail, M)
    adj = (R-residue) % 3 if m % 3 == 0 else 0
    residue += adj*29*(4-(1 << (d-1)))
    require((R-residue) % g == 0)
    digit = 0
    if z > 1:
        digit = ((R-residue)//g * pow(348//g, -1, z)) % z
    a = u*P+suffix(M, tail, adj, digit)
    require(a0 <= a < a0+30*P and height(a, s-a, M) == R % M)
    return a, s-a


def main():
    # Verify all settings in a dense packed lane by the original f recurrence.
    d, p = 48, 32
    ds = list(range(3, 22, 3))
    M = (2**d-1)*2**7
    for centre in (p, p+1):
        initial = None
        for x in range(1 << len(ds)):
            bits = [(x >> j) & 1 for j in range(len(ds))]
            v = stack(d, centre, ds, bits)
            a = (21 << (12*d)) + v
            b = (18 << (12*d)) - 1 - v
            y = height(a, b, M)
            if not x:
                initial = y
            expected = initial + 87*sum(1 << (ell-1) for ell, bit in zip(ds, bits) if bit)
            require((expected-y) % M == 0)
    rng = Random(314159)
    cases = 0
    for M in list(range(1, 97)) + [792, 29**2, 2**20, 2**31-1, 2**32-1,
                                    (2**31-1)*(2**32-1), 2**8*3**3*29]:
        K = params(M)[-1]
        P = 1 << K
        for _ in range(2):
            R = 2*rng.randrange(M)+1
            t = rng.randrange(80, 100)
            if M % 29 == 0:
                t += ((R-111+353)*pow(353*P, -1, 29)-t) % 29
            s = t*P-1
            compile_cell(M, R, s, rng.randrange(1, 12*P))
            cases += 1
    print("OK:", 2*(1 << len(ds)), "dense lane settings and", cases, "full decodes")
    print("K for 2^31-1, 2^32-1, their product:",
          [params(M)[-1] for M in [2**31-1, 2**32-1, (2**31-1)*(2**32-1)]])


if __name__ == "__main__":
    main()
