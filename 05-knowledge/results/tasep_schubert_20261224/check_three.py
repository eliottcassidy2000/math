"""Test the witness in THREE.md directly against Long (1) and (4) at u=0.

Run python3 check_three.py. The input is every rotation class for n=3..7.
Only the new witness for each state with at least three inverse descents
is evaluated. No positivity or Pieri expansion is assumed by the check.
"""
from collections import Counter
from functools import lru_cache
from itertools import product


def decode(code, size):
    unused = list(range(1, size + 1))
    return tuple([unused.pop(i) for i in code] + unused)


def length(w):
    return sum(y < x for i, x in enumerate(w) for y in w[i + 1:])


def witness(H, n, L):
    m = len(H)
    lam = [sum(i + h <= j for i, h in enumerate(H, 1)) for j in range(m + 1)]
    levels = []
    j = m
    while j:
        levels.append(j)
        j = lam[j]
    assert len(levels) == L
    r, t = levels[1], levels[-1]
    p = [0] + [h + lam[i] for i, h in enumerate(H, 1)]
    f = [p[i] - i for i in range(1, m + 1)]
    C = decode([n - j + lam[j] for j in range(1, m + 1)], n + r)
    R = decode(f, n + r)
    M = min(R[:t])
    v = max(x for x in range(1, M) if x not in R[:r])
    d = M - v
    assert 1 <= d <= r - levels[2] - 1
    V = [p[i + h] for i, h in enumerate(H, 1) if i + h <= m]
    gamma = list(range(n + r + 1))  # sentinel at zero
    for x in V[-d:]:
        gamma[x], gamma[x + 1] = gamma[x + 1], gamma[x]
    rho = [gamma[x] for x in R]
    b = R.index(v)
    for x in range(v + 1, M + 1):
        a = R.index(x)
        rho[a], rho[b] = rho[b], rho[a]
    sigma = tuple(rho[C.index(i)] for i in range(1, n + r + 1))
    assert length(rho) == sum(f) == length(C) - length(sigma)
    return d, sigma, tuple(rho), lam, f


@lru_cache(None)
def schubert(w):
    """Ordinary monomials by the last descent transition, Long (2)."""
    n = len(w)
    if n == 1:
        return Counter({(0,): 1})
    if w[-1] == n:
        return Counter({a + (0,): u for a, u in schubert(w[:-1]).items()})
    j = max(i for i in range(n - 1) if w[i] > w[i + 1])
    s = max(i for i in range(j + 1, n) if w[i] < w[j])
    v = list(w)
    v[j], v[s] = v[s], v[j]
    out = Counter({a[:j] + (a[j] + 1,) + a[j + 1:]: c
                   for a, c in schubert(tuple(v)).items()})
    for i in range(j):
        if v[i] < v[j] and not any(v[i] < x < v[j] for x in v[i + 1:j]):
            y = v.copy()
            y[i], y[j] = y[j], y[i]
            out.update(schubert(tuple(y)))
    return out


@lru_cache(None)
def factors(i, lam, remaining):
    """Terms of total transfer 'remaining' to z_1,...,z_i for this column."""
    if not i:
        return [((), 0, 1)] if not remaining else []
    ans = []
    limit = remaining if i <= lam else min(remaining, 1)
    for k in range(1 + limit):
        for alpha, b, c in factors(i - 1, lam, remaining - k):
            a = alpha + (k,)
            if k and i <= lam:
                # [x^k] (1-x)/(1-q*x) = q^k - q^(k-1) for positive k
                ans.extend([(a, b + k, c), (a, b + k - 1, -c)])
            else:
                ans.append((a, b, c if k == 0 else -c))
    return ans


def constant_term(rho, lam, f):
    """Eliminate z_m,...,z_1 directly, retaining signed coefficients."""
    m = len(f)
    raw = schubert(rho)
    assert all(not any(a[m:]) for a in raw)
    poly = Counter({(a[:m], 0): u for a, u in raw.items()})
    for j in range(m, 0, -1):
        nxt = Counter()
        for (a, b), value in poly.items():
            if value and a[-1] >= f[j - 1]:
                for delta, d, c in factors(j - 1, lam[j], a[-1] - f[j - 1]):
                    new = tuple(x + y for x, y in zip(a, delta))
                    nxt[new, b + d] += value * c
        poly = nxt
    return {b: u for (a, b), u in sorted(poly.items()) if u}


def run():
    for n in range(3, 8):
        total = checked = strict = 0
        hist = Counter()
        for mult in product(*(range(h) for h in range(2, n))):
            H = tuple(h for h, count in enumerate(mult, 2) for _ in range(count))
            w = list(range(1, n + 1))
            for h in H:
                w.insert(n - h, w.pop())
            total += 1
            L = sum(w.index(i) > w.index(i + 1) for i in range(1, n))
            if L < 3:
                continue
            d, sigma, rho, lam, f = witness(H, n, L)
            poly = constant_term(rho, lam, f)
            lower = dict.fromkeys(range(d, d + L - 1), 1)
            assert all(poly.get(j, 0) >= 1 for j in lower), (w, sigma, poly)
            assert all(v > 0 for v in poly.values())
            if n == 5:
                assert sigma[:-1] == (2, 7, 5, 3, 1, 4, 6) and poly == {1: 1, 2: 1}
            if poly != lower and not strict:
                print("first strict", "w", w, "sigma", sigma, "degrees", poly)
            hist[L] += 1
            strict += poly != lower
            checked += 1
        print("n", n, "classes", total, "checked", checked, "strict", strict,
              "inverse descents", dict(sorted(hist.items())))


if __name__ == "__main__":
    run()
