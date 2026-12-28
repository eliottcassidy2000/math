"""Finite arithmetic checks for torus-joint-addresses.md. No node totals."""
from collections import Counter
from fractions import Fraction as Fr
from math import gcd, lcm

G, F, L, Q = 65, 249856, 999424, 30420
RAW, WRAP = (53711, 164879), (607199, 829535)


def rev(x, n):
    return int(f'{x:0{n}b}'[::-1], 2)


def support():
    for m, n, s in [(21, 65, 16), (21, 15, 16)]:
        counts = Counter((x % m, rev(x, s) % n) for x in range(2**s))
        if n == 65:
            assert len(counts) == m*n
        else:
            assert len(counts) == m*n//3
            assert all((u+v) % 3 == 0 for u, v in counts)
        print("Forward/reverse support", m, n, len(counts), "of", m*n)


def crt(a, m, b, n):
    h = gcd(m, n)
    assert (a-b) % h == 0
    x = a + m*((b-a)//h*pow(m//h, -1, n//h) % (n//h))
    assert (x-a) % m == (x-b) % n == 0
    return x % lcm(m, n)


def residue(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def choose(ell, z0, fwd, goal, ring):
    # Search forward-class representatives with high bit one.
    z = (1 << (ell-1)) + ((z0-(1 << (ell-1))) % fwd)
    for _ in range(100000):
        assert z < (1 << ell)
        a = (1 << ell)-1-rev(z, ell)
        if (a-goal) % ring == 0:
            assert (z-z0) % fwd == 0
            return z, a
        z += fwd
    raise AssertionError("test sample failed")


def chain(x, y, B, targets):
    # Three transitions. Every two-bit switch string appears once.
    # These scale choices test the identities, not the asymptotic sieve.
    k, r, n, u, ring = 3, 36, 58, 492, G**2
    D = Fr(0)
    for _ in range(n):
        D = (570+976*D)/G
    for _ in range(r):
        D = (Q+L*D)/G
    D = 234 + F*D/G
    assert residue(23*D-86, 296) == 0
    base = G**(r+n+1)*23**u
    H, g = 2**128, 1
    N = F*L**r * 976**n * 272**u
    rho = Fr(1)
    w = 0
    ell = N.bit_length()+256
    s = 2048 + k*(ell+20)
    Z = H*N*2**s
    v0 = 49*Z % ring
    assert gcd(v0, ring) == 1
    # b = 1 mod ring and V = 1 mod B. Independently fix V mod ring.
    vf = crt(v0, ring, 1, B)
    step = B*ring
    meshes, slopes = [], []

    def qgoal(H, g):
        gt = base//(g*G)
        vu = 13*y*gt*pow(x, -1, B) % B
        return (((1-H*F*vu)*pow(13*gt, -1, B)
                 - H*(15210-F))*pow(G, -1, B)-g) % B

    for i, xi in enumerate(targets):
        bp, bf = RAW[i//2]*L + G*WRAP[i % 2], F*L
        beta = bp*pow(bf, -1, ring) % ring
        yi = (1+2*B*xi)*pow(v0, -1, ring) % ring
        if i == 0:
            q0 = crt(702, 1024, qgoal(H, g), B)
            q, P = choose(128, q0, 1024*B, H*yi-beta, ring)
            assert P >> 118 == 522 and P % 2 == 0
        else:
            d, h = (164, 20) if rho <= 1 else (65, 8)
            rho *= Fr(37, 34)**d / 2**h
            E = N//17**d
            e = E//gcd(E, 296)
            H1 = H*296*(1 << ell)
            z0 = residue((23*D-86)/296 - 2**ell*D, e)
            z1 = (qgoal(H1, g*23)-23*q-H*86)*pow(H*296, -1, B) % B
            goal = ((296*(H*yi-P)*pow(g, -1, ring)-113)
                    *2**ell*pow(23, -1, ring)-beta) % ring
            z, pz = choose(ell, crt(z0, e, z1, B), e*B, goal, ring)
            assert z % 2**20 == 190814 and pz % 2 == 0
            P = 296*2**ell*P + g*(113*2**ell+23*pz)
            q = 23*q + H*(86+296*z)
            H, g = H1, g*23
            s -= ell+h
            w += d
            N = N//272**d * 296**(d-1)
        assert q % B == qgoal(H, g)
        slope = (P*bf+g*bp)*pow(H*bf, -1, ring) % ring
        assert slope == yi
        slopes.append((slope, P, g, H))
        M = H*N
        end = (base//g)*D
        assert end.denominator == 1
        off = 49*M*2**s + 13*(base + q*(base//g)+H*int(end))
        vf = crt(vf, step, off, 13*M)
        step = lcm(step, 13*M)
        meshes.append((M, off, s))

    assert lcm(*(m for m, _, _ in meshes)) == M*17**w
    V = 55*Z + (vf-55*Z) % step
    assert 54*Z < V < 57*Z
    for M, off, s in meshes:
        suffix, left = divmod(V-off, 13*M)
        assert left == 0 and 0 <= suffix < 2**s
    b = (20*P+9*g)*V//(20*H)
    b += (1-b) % (B*ring)
    readings = []
    for i, (slope, P, g, H) in enumerate(slopes):
        theta = Fr(H*b-P*V, g*V)
        assert Fr(2, 5) < theta < Fr(1, 2)
        if i < k:
            gap = F*theta-53711-193*268
            assert Fr(6666,100) < gap < Fr(6668,100)
        readings.append((slope*V-b)*pow(2*B, -1, ring) % ring)
    assert readings == [a % ring for a in targets]
    print("Direction", x, y, "error classes modulo", ring, readings)


if __name__ == '__main__':
    support()
    for direction in [(27792, 26071, 7*1597**2), (193, 181, 189*1597**2)]:
        chain(*direction, (0, 0, 0, 0))
        chain(*direction, (1, -1, 0, 42))
