"""Certified volume bounds and small shell checks for chan-pak-prime-port-matching."""
from fractions import Fraction as F
from math import gcd, isqrt


def lower(left, right, angle, n=128):
    """L and R in hundredths, lambda in tenths. Lower bound for I / B."""
    scale = 10**9
    denom = (10*n)**2

    def product(i, j):
        # (2 + x_i y_j) * denom
        return 2*denom + (angle*n + (10-angle)*i)*(angle*n + (10-angle)*j)

    subtotal = 0
    for i in range(n):
        for j in range(n):
            lo, hi = product(i, j), product(i+1, j+1)
            z = min(F(right**2*lo, 10000*denom), F(10000*denom, left**2*hi))
            if z > 1:
                t = (z-1)/(z+1)
                log_lower = 2*(t + t**3/3 + t**5/5)
                subtotal += (log_lower*F(denom**2, hi**2)*scale).__floor__()
    area = F(right**2-left**2, 20000)*(1-F(angle, 10))
    return F(subtotal, n*n*scale)*(1-F(angle, 10))**2 / area


def check_shell():
    # Independent enumeration. Store values admitting a nonprimitive endpoint.
    top = 3001
    seen = set()
    for u in range(1, isqrt(top)+1):
        for h in range(1, u+1, 2):
            if gcd(h, u) == 1:
                continue
            for v in range(1, min(isqrt(top), top//(2*u))+1):
                for b in range(1, v+1, 2):
                    n = h*b + 2*u*v
                    if n > top:
                        break
                    m = isqrt(n)
                    if m//2 <= min(u, v) and max(u, v) <= m:
                        seen.add(n)
    assert seen == {n for n in range(3, top+1, 2)
                    if any(n % d == 0 for d in range(3, isqrt(n)+1, 2))}
    print("Nonprimitive endpoint iff composite for every odd N from 3 to", top)


def bridge_groups(n):
    """Directed primitive matches in the 46/80/6 sector, by cross divisibility."""
    from collections import Counter
    groups = Counter()
    assert n % 7 == 0
    for u in range(1, isqrt(80**2*n//10000)+1):
        if 10000*u**2 < 46**2*n:
            continue
        for h in range(1, u+1, 2):
            if 10*h < 6*u or gcd(h, u) != 1:
                continue
            b = (n * pow(h, -1, 2*u)) % (2*u)
            v = (n-h*b)//(2*u)
            if not (46**2*n <= 10000*v*v <= 80**2*n and
                    6*v <= 10*b <= 10*v and gcd(b, v) == 1):
                continue
            assert gcd(h*b, 2*u*v) == gcd(h, v)*gcd(b, u)
            assert u % 7 or v % 7
            groups["u" if u % 7 == 0 else "v" if v % 7 == 0 else "neither"] += 1
    assert groups["u"] == groups["v"]
    print("Bridge classes", n, dict(groups))


if __name__ == "__main__":
    check_shell()
    for l, r, a, bound in [(50, 100, 0, 32049), (46, 80, 6, 13523),
                           (46, 80, 7, 9883)]:
        rho = lower(l, r, a)
        assert rho > F(bound, 100000)
        print((l, r, a), "lower bound on I/B", rho, "approx.", float(rho))
    bridge_groups(7*1000003)
