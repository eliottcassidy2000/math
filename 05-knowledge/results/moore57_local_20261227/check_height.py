"""Directed rounding of natural logs and two necessary height tests."""
from math import factorial
from fractions import Fraction as F

N = 2**17
# Use ln(2) in [L, L+1]/10^18, from 2 atanh(1/3).
scale, L = 10**18, 693147180559945309
a = 2*sum(F(1, j * 3**j) for j in range(1, 43, 2))
b = a + F(9, 4*43*3**43)
assert L < a*scale < b*scale < L+1
assert 69*(17*693-1000)*N > 736*1001*N+20_000_000


def log2_lower(n):
    # Exact lower approximation with 32 bits after the point.
    k = n.bit_length()-1
    m = n << (128-k)
    for i in range(32):
        m = m*m >> 128
        k *= 2
        if m >= 1 << 129:
            m >>= 1
            k += 1
    # If flooring could change a bit, this value would still be a lower bound.
    return k


def log_bounds(n):
    # To certify an upper bound too, round the iterated mantissa upward.
    a = log2_lower(n)
    k = n.bit_length()-1
    m = n << (128-k)
    for i in range(32):
        m = -((-m*m) >> 128)
        k *= 2
        if m >= 1 << 129:
            m = (m+1) >> 1
            k += 1
    assert (1 << 128) <= m <= (1 << 129)
    return a*L, (k+1)*(L+1)


den = scale << 32
weight = [0, 736, 472, 400, 328, 270, 230, 199, 173, 154, 138]
prime = list(range(N+1))
for p in range(2, N+1):
    if p == prime[p]:
        for x in range(p*p, N+1, p):
            if prime[x] == x:
                prime[x] = p
lo, hi = {}, {}
val = [0]*(N+1)
R = 1
count = sum_hi = 0
lprod = hprod = wlo = whi = 0
lastB = lastH = 0
for n in range(1, N+1):
    if n > 1 and prime[n] == n:
        lo[n], hi[n] = log_bounds(n)
        if n <= 48:
            R *= n
            count += 1
            sum_hi += hi[n]
    x = 2 if n == 1 else n
    if n == 1:
        lo[2], hi[2] = log_bounds(2)
    while x > 1:
        p = prime[x]
        x //= p
        old = val[p]
        val[p] = min(10, old+1)
        diff = weight[val[p]] - weight[old]
        lprod += lo[p]
        hprod += hi[p]
        wlo += diff*lo[p]
        whi += diff*hi[p]
    if 2 <= n <= 48:
        if (6*R*sum_hi**count)**2 > 2*factorial(n)*(5*den**count*factorial(count))**2:
            lastB = n
    if 69*lprod < whi+20000*den:
        assert 69*hprod < wlo+20000*den
        lastH = n

print("Baker direct upper screen through 48", lastB)
print("Cyclic height product screen through", N, "last survivor", lastH)
assert (lastB, lastH) == (47, 5956)
