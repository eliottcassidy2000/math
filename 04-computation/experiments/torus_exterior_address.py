"""Finite arithmetic for torus-exterior-address.md. No tournament enumeration."""
from math import gcd, lcm, comb, isqrt

G, F, L = 65, 249856, 999424
P = 1597
K = 189*P**2
PRIMES = (3, 5, 7, 13, 17, 19, 23, 37, 41, 61, 1597, 109961)


def rev(x, n):
    assert 0 <= x < 1 << n
    return int(f'{x:0{n}b}'[::-1], 2)


def join(u, v):
    g, f, r = u
    h, l, s = v
    return g*h, f*l, r*h+f*s


def crt(x, a, y, b):
    c = gcd(a, b)
    assert (x-y) % c == 0
    ans = (x+a*((y-x)//c)*pow(a//c, -1, b//c)) % lcm(a, b)
    assert (ans-x) % a == (ans-y) % b == 0
    return ans


def small_checks():
    J = lcm(*(p-1 for p in PRIMES))
    assert J == 2895686640
    for p in PRIMES:
        assert all(p % a for a in range(2, isqrt(p)+1))
        assert pow(2, J, p) == 1
        assert (4*pow(2, J, p)+2*pow(3, J, p)-2) % p == (2 if p == 3 else 4)
    for t in range(1, 60):
        assert 4*2**t+2*(3**t-1) == 2**(t+2)+2*sum(
            comb(t, i)*2**i for i in range(1, t+1))
    for ell in (300017, 500009, 700001):
        # Check the nonzero 2-by-2 determinant used for pairs of hits.
        assert all(ell % d for d in range(2, isqrt(ell)+1))
        for d in range(1, 6):
            if 3**(2*d) < ell:
                assert (pow(2, d, ell)-pow(3, d, ell)) % ell
    print("factor sieve period", J, "two-cover binomial checks", 59)


def data():
    # Finite-scale mesh control, using only the needed local units at t=240.
    t, k, h = 240, 768, 16
    T = 1 << t
    A, D, R = (65, F, 15210)
    for letter in [(65, L, 30420)]*5+[(G, 976, 570)]*4:
        A, D, R = join((A, D, R), letter)
    old = join((A, D, R), (23**12, 272**12, 0))
    base = join((A, D, R), (23**12, 296**12, 0))
    A, D, R = old
    assert R*pow(A, -1, 1024) % 1024 == 234
    assert 1023-rev(522, 10) == 702
    checked = 0
    for num in range(1 << h):
        if not 2*(1 << h) < 5*num or 2*(num+1) >= (1 << h):
            continue
        w0 = (1 << h)-1-rev(num, h)
        d = (234-w0)*pow(703, -1, 1024) % 1024
        assert d & 1 and d < 1024
        q0 = ((R*pow(A, -1, 1 << h)-w0)*pow(d, -1, 1 << h)-1) % (1 << h)
        assert q0 % 1024 == 702
        assert (R*pow(A, -1, 1 << h)-d*(1+q0)) % (1 << h) == w0
        checked += 1
    print("all interior 16-bit cells", checked)
    num = 29297
    assert 111691*(1 << h) < num*F < (num+1)*F < 111711*(1 << h)
    w0 = (1 << h)-1-rev(num, h)
    d = (234-w0)*pow(703, -1, 1024) % 1024
    assert d == 7
    gs, fs = T+1, 4*T+2*3**t-2
    assert gcd(gs*fs, 13*K*17*37*61) == 1
    new = join(base, (gs**d, fs**d, 0))
    A1, D1, R1 = new
    D0 = gcd(D, (1 << k)*D1)
    assert D == D0*17**12
    lam, mu = gs**d, (gs**d-1)//T
    assert A1 == A*lam and lam == 1+mu*T
    q0 = ((R*pow(A, -1, 1 << h)-w0)*pow(d, -1, 1 << h)-1) % (1 << h)
    print("forbidden-band cell", num, "copies", d, "low bits of w", w0 % 1024)
    for mode in ("raw", "compensated"):
        x, y, m = (27792, 26071, K//27) if mode == "raw" else (193, 181, K//9)
        tests = 0
        for target in [0, 1, 7, 1597, 1597**2, K-1]:
            def prefix(scale, total):
                u = total//G
                free = 13*y*pow(x, -1, m)*u
                return (((target-scale*F*free)*pow(13*u, -1, m)
                         - scale*(15210-F))*pow(G, -1, m)-1) % m

            T1 = T << k
            q = crt(q0, 1 << h, prefix(T, A), m)+T//2
            q -= (T//2 % ((1 << h)*m))
            if q < T//2:
                q += (1 << h)*m
            assert T//2 <= q < T and q % m == prefix(T, A)
            wD = ((R-(R1 << k))*pow(A, -1, D0)-mu*(1+q))*pow(lam, -1, D0)
            wM = (prefix(T1, A1)-q)*pow(T, -1, m)
            w = crt(wD, D0, wM, m)
            w += ((2**(k-1)-w+D0*m-1)//(D0*m))*D0*m
            assert 2**(k-1) <= w < 2**k and w % (1 << h) == w0
            q1 = q+T*w
            assert q1 % m == prefix(T1, A1)
            assert (T1-1-rev(q1, t+k)) >> (k-h) == ((T-1-rev(q, t)) << h)+num
            old0 = 13*((1+q)*A+T*R)
            new0 = 13*((1+q1)*A1+T1*R1)
            # Choose the same final total f class modulo 13, with no real calibration.
            old0 += 49*T*D*pow(2, next(i for i in range(12) if (T*D*2**i)%13 == 1))
            new0 += 49*T1*D1*pow(2, next(i for i in range(12) if (T1*D1*2**i)%13 == 1))
            a, b = 13*T*D, 13*T1*D1
            v = crt(old0, a, new0, b)
            assert lcm(a, b) == b*17**12
            v = crt(v, lcm(a, b), target, K)
            for scale, total, qx in [(T, A, q), (T1, A1, q1)]:
                u = total//G
                vu = (v-13*(G*(1+qx)+scale*(15210-F))*u)*pow(scale*F, -1, m)
                assert (x*vu-13*y*u) % m == 0
                assert ((L-G)*vu+13*(G+30420-L)*u) % P
            assert (old0-new0-13*T*A1) % gcd(a, b)  # one-bit hostile control
            tests += 1
        print(mode, "simultaneous meshes and hostile controls", tests)


if __name__ == "__main__":
    small_checks()
    data()
