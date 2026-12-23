"""Finite checks of the matching pairs and the Padovan clock at 23."""
from math import isqrt
from chan_pak_carry_sieve import f, joint, prime


def marked(u):
    p = cost = 0
    for bit in bin(u)[2:]:
        if bit == '1':
            cost -= (p+1)//2
        p = 2*p+int(bit)
    return cost


def possible(n, e):
    # Test the marked parameter space. The width theorem supplies its words.
    for addr in range(e, 2*n, 2):
        for u in range(n):
            p = 37-10*e+38*addr+22*u
            b = 37+94*addr+46*u
            if (p-b) % n == (7*p-b-2) % n == 0:
                return True
    return False


def mul(a, b, p):
    # Coordinates in 1,t,t^2 with t^3 = t+1.
    z = [0]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    for k in (4, 3):
        z[k-3] += z[k]
        z[k-2] += z[k]
    return tuple(x % p for x in z[:3])


ONE = (1, 0, 0)
T = (0, 1, 0)


def power(n, p):
    v, w = ONE, T
    while n:
        if n & 1:
            v = mul(v, w, p)
        w = mul(w, w, p)
        n //= 2
    return v


def root_count(p):
    # The kernel of multiplication by t^p-t has one dimension per root in F_p.
    a, b, c = power(p, p)
    g = (a, (b-1) % p, c)
    rows = [g, mul(g, T, p), mul(g, (0, 0, 1), p)]
    rank = 0
    for j in range(3):
        pivot = next((r for r in range(rank, 3) if rows[r][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        v = rows[rank]
        for r in range(rank+1, 3):
            w = rows[r]
            rows[r] = tuple((x*v[j]-y*w[j]) % p for x, y in zip(w, v))
        rank += 1
    return 3-rank


def run():
    for i in range(1, 10001):
        assert f(i) == i-i%2+2*marked(i)
    for n in range(1, 129):
        assert possible(n, 0) == (n % 3 != 0 and n % 16 != 0)
        assert possible(n, 1) == (n % 3 != 0 and n % 4 != 0)
    assert next(j for j in range(1, 507) if power(j, 23) == ONE) == 506
    U = 3940495
    p, b, upper = joint(U)
    assert U % 23 == 20 and f(U) == 230634 and f(U) % 23 == 13
    assert (p, 7*p, b, upper) == (108930377, 762512639, 285079787, 285079789)
    assert p % 23 == b % 23 == 8 and (7*p) % 23 == upper % 23 == 10
    assert p == 6243**2 + 23*1744**2
    x, y = -2336, 9957
    assert b == 2*x*x + x*y + 3*y*y
    for v, expected in ((p, 3), (b, 0), (upper, 1)):
        assert prime(v)
        represented = any(isqrt(v-23*j*j)**2 == v-23*j*j
                          for j in range(isqrt(v//23)+1))
        assert represented == (expected == 3)
        assert root_count(v) == expected
        # Apply the functional (0,1,1) to the reduced power.
        _, a, c = power(v-1, v)
        padovan = (a+c) % v
        assert (padovan == 0) == represented
        print(v, "roots", expected, "Padovan residue", padovan)


if __name__ == "__main__":
    run()
