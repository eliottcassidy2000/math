"""Finite inequalities for the balanced split theorem. No graph search."""
from math import comb


def lower_bound(t, e):
    n = 14 + t
    m = 2*n
    values = []
    for u in range(min((n-e)//2, 1 if t == 0 else n) + 1):
        k = n-e-u+int(e > 0)
        same = comb(2*e, 2) + n-e + 4*u
        direct = (t+1)*(n-e-u) + int(t == 0) + (n-e if e else 0)
        for a in range(k+1):
            special = (n-e)*max(0, a-1)
            remainder = comb(m, 2) - same - direct - special - 4*int(t == 0)
            K = max(0, (remainder + 2*t + 2)//(2*t + 3), ((a-2)*(m-a) + 1)//2)
            values.append(K - 56*t + n-e)
    return min(values)


for t, count in [(0, 10), (1, 6)]:
    bounds = [lower_bound(t, e) for e in range(count)]
    print("t =", t, "lower bounds by increasing e:", bounds)
    if t == 0:
        assert min(bounds) > 57
    else:
        assert all(x >= 17-e for e, x in enumerate(bounds))

for r in range(21, 58):
    assert 14*(17*r - 42) - 15*r > 0
    assert (14*(17*r - 42) - 15*r)**2 > 14**2 * 64 * 56 * r
print("Final strict inequality verified for 21 through 57 columns.")
