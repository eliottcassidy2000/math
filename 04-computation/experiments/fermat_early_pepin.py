"""Exact checks for the Fermat residue n squarings before Pépin. Python 3.10+."""
from math import gcd
from fermat_sparse_torsion import budget


def check(ok):
    if not ok:
        raise ArithmeticError("Fermat residue check failed")


def target(n):
    m = 2 << n
    u = pow(3, m // 4, m*m)
    check((u-1) % m == 0)
    a = (-(u-1)//m) % m
    check(a % 4 == 3)
    return a


def orbit(n):
    k = 1 << n
    m = 2*k
    p = (1 << k)+1
    d = k-n-1
    a = target(n)
    x = pow(3, 1 << d, p)
    y = pow(2, a, p)
    pepin = pow(3, 1 << (k-1), p)
    check(pow(x, k, p) == pepin)
    check(gcd(p, x-y) == (p if n <= 4 else 1))
    check((x == y) == (pepin == p-1) == (n <= 4))
    if n <= 4:
        check(all(p % j for j in range(2, 1 + (1 << (k//2)))))
        v = pow(3, 1 << (d-1), p)
        b = 1 << (k//4)
        z = pow(2, (a-1)//2, p) * (b-b**3) % p
        check(v in (z, p-z))
    else:
        # Check the whole signed one-term family, not only the predicted value.
        check(x & (x-1) != 0 and (p-x) & (p-x-1) != 0)
    print("orbit", n, "depth", d, "a", a, "match", x == y)


def shift(v, j):
    """Multiply by zeta**j in the integral power basis, zeta**len(v)=-1."""
    e = len(v)
    j %= 2*e
    return [v[(i-j) % e] * (-1 if (i-j) // e % 2 else 1) for i in range(e)]


def mul(u, v, mod):
    w = [0]*len(u)
    for i, a in enumerate(u):
        if a:
            w = [(x+a*y) % mod for x, y in zip(w, shift(v, i))]
    return w


def power(v, k, mod):
    w = [1] + [0]*(len(v)-1)
    while k:
        if k & 1:
            w = mul(w, v, mod)
        v = mul(v, v, mod)
        k //= 2
    return w


def formal(n):
    # No primality assumed. Check in the actual truncated cyclotomic rings.
    r, e = n+1, 1 << n
    m = 2*e
    mod = 2*m
    one = [1]+[0]*(e-1)
    g = [((1 << e)+1) % mod]+[0]*(e-1)
    for j in range(2, r+1):
        size = 1 << j
        c = 1 << (m//size)
        v = one[:]
        for a in range(1, size//2, 2):
            z = shift(v, -pow(a, -1, size)*(m//size))
            v = [(x-c*y) % mod for x, y in zip(v, z)]
        g = mul(g, power(v, size//2, mod), mod)
    lam = [1, -1]+[0]*(e-2)
    w = [(x+y+z) % mod for x, y, z in zip(
        one, power(lam, e-2, mod), power(lam, e-1, mod))]
    check(g == power(w, m, mod))
    expected = [(x+m*(y+z)) % mod for x, y, z in zip(
        one, power(lam, e-4, mod), power(lam, e-1, mod))]
    check(g == expected and g != one)
    # Difference in (2 lambda) iff even coefficients and half-sum even.
    conjugate = [0]*e
    for i, v in enumerate(w):
        j = 3*i % m
        conjugate[j % e] += v if j < e else -v
    diff = [x-y for x, y in zip(power(w, 3, 4), conjugate)]
    check(all(x % 2 == 0 for x in diff) and sum(diff) % 4 == 0)

    h = one[:]
    for j in range(1, m, 2):
        for _ in range(2-3*j//m):
            h = [(x-2*y) % 3 for x, y in zip(h, shift(h, -pow(j, -1, m)))]
    check(h == [x % 3 for x in shift(one, -3*target(n))])
    if n <= 4:
        # Evaluate J(chi,chi) J(chi^2,chi) directly.
        p = (1 << e)+1
        lookup = {pow(2, i, p): i for i in range(m)}
        def jacobi(a):
            s = [0]*e
            for t in range(2, p):
                j = lookup[pow(t**a*(1-t), (p-1)//m, p)]
                s[j % e] += (1 if j < e else -1)
            return s
        exact = one[:]
        for j in range(1, m, 2):
            for _ in range(2-3*j//m):
                exact = [x-2*y for x, y in zip(exact, shift(exact, -pow(j, -1, m)))]
        check(max(map(abs, exact)) <= p)
        direct = [0]*e
        other = jacobi(2)
        for i, v in enumerate(jacobi(1)):
            direct = [x+v*y for x, y in zip(direct, shift(other, i))]
        check(direct == exact)
    print("cyclotomic identities", n, "direct Jacobi comparison", n <= 4)


def main():
    for n in range(2, 15):
        orbit(n)
    for n in range(3, 9):
        formal(n)
    for n in range(2, 501):
        m = 2 << n
        a = target(n)
        check(target(n+1) % m == (a + m//2) % m)
        if n <= 15:
            jset = range(1, m, 2)
            u = sum(pow(j, -1, m)*(3*j//m) for j in jset if j % 8 in (1, 3))
            check((u+3*a) % m == 0)
    check(target(33) == 5223695811)
    print("F_33 target exponent only", target(33))
    lower = []
    for h in range(2, 9):
        t = 1 << (h-1)
        lower.append(next(w for w in range(2, 40)
                          if t**(w-1)*budget(w+1, w**t+2) >= 1 << 32))
    check(lower == [27, 14, 10, 7, 6, 5, 5])
    print("conditional signed weights, h=2..8, n>=33", lower)


if __name__ == "__main__":
    main()
