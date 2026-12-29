"""Decode the first 160 coefficients from one zero derivative. Stdlib only."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

L, Q = 160, 10**250


def up(a, b):
    return -(-a // b)


def atan_inv(d):
    # Even and odd alternating partial sums enclose atan(1/d).
    s = sum(F((-1)**j, (2*j + 1)*d**(2*j + 1)) for j in range(200))
    return s, s + F(1, 401*d**401)


def weights():
    # All subsequent intervals use integers in units of 1/Q.
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    p, r = floor(Q*(16*a - 4*d)), ceil(Q*(16*b - 4*c))
    assert 3*Q < p < r < 4*Q
    lo = hi = term_lo = term_hi = Q
    for j in range(1, 261):
        term_lo = term_lo*p // (j*Q)
        term_hi = up(term_hi*r, j*Q)
        lo += term_lo
        hi += term_hi
    hi += term_hi  # Remaining ratios are less than 1/2.
    x, y = Q*Q // hi, up(Q*Q, lo)  # exp(-pi)
    lo = hi = Q
    w = [(0, 0)]
    for n in range(1, 2*L + 1):
        lo = lo*x // Q
        hi = up(hi*y, Q)
        w.append((lo*(2*n*p - Q)//Q, up(hi*(2*n*r - Q), Q)))
    return w


def decode():
    w = weights()
    u, v = {}, {}
    least = {n: next(p for p in range(2, n+1) if n % p == 0)
             for n in range(2, 2*L+1)}

    def extend():
        b = [0, 1]
        for n, p in least.items():
            j = n // p
            t = u.get(p, 0)*b[j]
            if j % p == 0:
                t -= v.get(p, 0)*b[j//p]
            b.append(t)
        return b

    for m in range(2, L+1):
        p = least[m]
        if m not in (p, p*p):
            continue
        b = extend()
        # J(reference)/2, with J(target)=0. The omitted tail divided
        # by c_m is <= sum_{j>L} 4*j^2*(1+j)/22^j, at most twice
        # its first term by the ratio test.
        a, z = w[m]
        assert 0 < a <= z
        tail = up(z*8*(L+1)**2*(L+2), 22**(L+1))
        lo, hi = Q//4 - tail, Q//4 + tail
        for t, (x, y) in zip(b, w):
            lo -= max(t*x, t*y)
            hi -= min(t*x, t*y)
        k = round(F(lo + hi, a + z))
        assert max((2*k - 1)*a, (2*k - 1)*z) < 2*lo
        assert 2*hi < min((2*k + 1)*a, (2*k + 1)*z)
        if m == p:
            assert abs(k) <= 2
            u[p] = k
        else:
            assert abs(k) <= 1
            v[p] = -k
    return extend(), u, v


b, u, v = decode()
print(f"J=0, indices 1 through {L}, {len(u)} traces, {len(v)} determinants")
for t in sorted(set(u.values())):
    print(f"trace {t}:", *(p for p in u if u[p] == t))
print("determinants:", v)
# Independent count only after the scalar reconstruction.
counts = [0]*(L+1)
for i in range(-isqrt(L), isqrt(L)+1):
    for j in range(-isqrt(L), isqrt(L)+1):
        if 0 < i*i+j*j <= L:
            counts[i*i+j*j] += 1
assert [4*x for x in b[1:L+1]] == counts[1:]
print("all 160 recovered shell counts agree with direct enumeration")
