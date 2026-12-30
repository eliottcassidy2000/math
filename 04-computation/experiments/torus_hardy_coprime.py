"""Exact controls for the squarefree reduction and the signed band bounds.

From the repository root run
python3 -B 04-computation/experiments/torus_hardy_coprime.py
The small tuple experiment is combinatorial only. No large-scale inference.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

rho = F("0.996939139550014668371844851365")
beta_min = 2*(1-rho-F(1, 10**30))
beta_max = 2*(1-rho)
C_hi = F("1.0004858688918")


def pair(k):
    return F(2, (k-1)**2*(k+2)), F(3*k-2, k*(k-1)*(k+2))


def budget():
    # For interval validation use the larger endpoint in BOTH cutoffs.
    x = 2*beta_max/67+F(3, 10**12)
    y = beta_max/77+F(1, 10**13)
    u, c = pair(10945)
    low = 146*u+(F(67, 2)-73*c)*x
    assert 4096*x < F(9, 10)
    u, c = pair(6290)
    b = F(1, 2)-c
    high = max((157*y-1)/2, 77*y-((2*c+u)*y-u)/b)
    assert min(x*67/2, 77*y) > beta_max
    assert low < beta_min and high < beta_min
    print("slack lower bounds in units of 1e-15 (low, high):",
          *[int((beta_min-v)*10**15) for v in (low, high)])
    assert 2*beta_min/67+F(2, 10**12) > F(1, 160000)
    assert 2*beta_max/67+F(2, 10**12) < x
    assert beta_max/77+F(5, 10**14) < y
    u, c = pair(22)
    b = F(1, 2)-c
    e = max(F(29, 20), u/b+(79-1/b)/40)
    assert e == F(1107529, 575400) < F(77, 40)
    print("power at R=M^(41/40):", e, "gain", F(77, 40)-e)
    assert C_hi**30 < F("1.0147") and C_hi**15 < F("1.0074")
    # Verify the vanishing moments symbolically in Lambda.
    terms = Counter({(0, 0): 1})
    for j in range(13):
        terms.update({(i+1, v-2*j-1): -w for (i, v), w in terms.items()})
    for i in range(14):
        assert sum(w for (k, v), w in terms.items() if k == i) == (-1)**i*comb(13, i)
    for j in range(14):
        z = Counter()
        for (i, v), w in terms.items():
            z[v+i*(2*j+1)] += w
        assert any(z.values()) == (j == 13)
    print("signed kernel: even moments 0 through 24 vanish, 26 survives")
    # Rational stand-in for the ratio, for a direct tent-shape check.
    lam = C_hi**2
    def h(t):
        def hat(x):
            return max(0, 1-abs(x))
        return hat(t)-(1+lam)*hat(t/lam)+lam*hat(t/lam**2)
    def bins(t):
        return [i for i in range(14) if h(t/lam**i)]
    assert bins(1) == bins(lam**15) == []
    for j in range(14):
        assert bins(lam**(j+1)) == [j]
        assert h(lam) == lam-1
    for j in range(15):
        assert bins((lam**j+lam**(j+1))/2) == [i for i in [j-1, j] if 0 <= i <= 13]
    print("tent endpoints, 14 centers and 15 open cells: passed")


def factors(n):
    result = Counter()
    d = 2
    while d*d <= n:
        while n % d == 0:
            result[d] += 1
            n //= d
        d += 1
    if n > 1:
        result[n] += 1
    return result


def mobius(n):
    f = factors(n)
    return 0 if any(e > 1 for e in f.values()) else (-1)**len(f)


def inverse(a):
    # Formal inverse through degree len(a)-1.
    assert a[0] == 1
    out = [1]
    for j in range(1, len(a)):
        out.append(-sum(a[i]*out[j-i] for i in range(1, j+1)))
    return out


def euler():
    limit = 8192
    points = Counter(x*x+y*y for x in range(-isqrt(limit), isqrt(limit)+1)
                     for y in range(-isqrt(limit), isqrt(limit)+1))
    cn, en, raw, stripped = [([0]*(limit+1)) for _ in range(4)]
    for n in range(1, limit+1):
        f = factors(n)
        raw[n] = points[n]//4
        stripped[n] = (2**len(f) if all(p > 13 and p % 4 == 1 and j == 1
                                       for p, j in f.items()) else 0)
        cn[n] = en[n] = 1
        for p, j in f.items():
            if p == 2:
                a = [1, -1]
            elif p % 4 == 3:
                a = [1, 0, -1]
            elif p <= 13:
                a = [1, -2, 1]
            else:
                a = [1, 0, -3, 2]
            a += [0]*j
            cn[n] *= a[j]
            en[n] *= inverse(a)[j]
    def convolution(a, b):
        z = [0]*(limit+1)
        for i in range(1, limit+1):
            for j in range(1, limit//i+1):
                z[i*j] += a[i]*b[j]
        return z
    assert convolution(cn, raw) == stripped
    assert convolution(en, stripped) == raw
    assert cn[3] == en[3] == 0
    for D in [17, 29, 17*29]:
        coeff = [0]*(limit+1)
        for n in range(D, limit+1, D):
            f = factors(n//D)
            if all(D % p == 0 for p in f):
                coeff[n] = 2**len(factors(D))*(-2)**sum(f.values())
        assert convolution(coeff, stripped) == [
            v if n % D == 0 else 0 for n, v in enumerate(stripped)]
    print("disk lattice enumeration, both Euler directions, and 3 slot divisors through", limit)
    assert 80*2000 == 20**4 == 400**2
    for j in range(1, 11):
        assert factors(160000**j) == {2: 8*j, 5: 4*j}
        assert inverse([1, -2, 1]+[0]*(4*j))[4*j] == 4*j+1
    for i in range(17):
        M = 2**i
        for d in range(1, min(2*M, 1500)):
            if d == 3:
                continue
            for j in range(20):
                D = 2**j
                if d & (d-1) and M < 4*d*D and d*D < 4*M:
                    assert D <= M
    print("10 balanced returns, dyadic rebanding control through M=2^16: passed")


def tuples():
    M = 4096
    labels = (29*73, 37*61, 41*53, 37*73, 41*73, 41*89, 53*73,
              53*89, 61*97, 73*97, 73*89, 61*113, 89**2,
              2081, 3121, 4093, 4933, 7901)
    assert all(M//2 < m < 2*M and all(p > 13 and p % 4 == 1
                                      for p in factors(m)) for m in labels)
    smooth = [n for n in range(1, 4*M+1) if set(factors(n)) <= {2, 5}]
    uv = [(u, v) for u in smooth for v in smooth if gcd(u, v) == 1]
    H = next(i for i in range(M) if i**160 > M**81)-1
    table = {}
    for m, n in product(labels, repeat=2):
        g = gcd(m, n)
        mu_sum = sum(mobius(d) for d in range(1, g+1) if g % d == 0)
        contact = min(abs(v*m-u*n) for u, v in uv) <= H
        table[m, n] = (mu_sum, contact)
    squarefree = {m: mobius(m)**2 for m in labels}
    result = Counter()
    for word in product(labels, repeat=4):
        pairs = list(combinations(word, 2))
        flag = prod(squarefree[x] for x in word)*prod(table[e][0] for e in pairs)
        # Independent check by dividing primes out of the entire product.
        assert flag == mobius(prod(word))**2
        if not flag:
            result["repeated"] += 1
        elif any(abs(m-n) <= H for m, n in pairs):
            result["near"] += 1
        elif any(table[e][1] for e in pairs):
            result["other"] += 1
        else:
            result["pass"] += 1
    assert all(result[k] > 0 for k in ("repeated", "near", "other", "pass"))
    print("4-slot projection control (not order 160), M=4096, L=13, floor H =", H)
    print(len(labels)**4, "ordered words:", sorted(result.items()))
    assert 13*29*17*37 == 13*37*17*29
    assert 12**160 < 512**81 < 252**160
    print("same product, ordinary separation switches: passed")


def site_margins():
    S = F("1.0605")
    margins = []
    for i in range(9980, 10605):
        lo, hi = F(i, 10000), F(i+1, 10000)
        alpha = max(F(".031"), hi-1+F(".00001"))
        B = (1+2*S+8*alpha+5*lo-28*alpha)/2
        length = F("3.8")+2*S-B
        h_min = F(3, 4)*length/(length+F(3, 2))
        assert h_min > F(3, 8) > 6*alpha
        assert 2*alpha < min(lo, B-S)
        mass = B/2-S-4*alpha-F(1, 2)
        deriv = min((5*lo-B)/14-2*alpha, (B-F("2.25")-S)/2-2*alpha,
                    (4*lo-B+S)/14-alpha, lo/8-2*alpha)
        kernel = (1-hi+alpha)/2
        assert mass >= F(".00066") and deriv > 0 and kernel >= F(".000005")
        margins.append((mass, deriv, kernel))
    print(len(margins), "rows, minimum mass, derivative, kernel margins:",
          *(min(col) for col in zip(*margins)))
    height = 2+4*S
    assert F("1.9")/28+S*F(57, 140) < F(1, 2)
    assert height == F("6.242")
    power = max((160-height)/80, F(29, 20))
    y = beta_max/F("76.88")
    assert (80-height/2)*y < beta_min and (157*y-1)/2 < beta_min
    assert power == F("1.921975")
    cross = F(3, 130)/(F(433, 65)-height)
    assert cross == F(50, 909)
    assert F("6.35329288") < height+beta_min/cross < height+beta_max/cross < F("6.35329289")
    assert (F("6.36")-3)*F(27, 208) < F(1, 2)
    print("height crossover", cross, "untrimmed budget through order 6.35")
    print("site exponent", height, "power at R=M^(41/40)", power)
    counts = Counter()
    for size in range(1, 11):
        for row in product("ELU", repeat=size):
            if "LU" in "".join(row):
                continue
            empty = row.count("E")
            runs = sum(side != "E" and (not j or side != row[j-1])
                       for j, side in enumerate(row))
            cost = runs + (0 if row[-1] == "L" else 2)
            assert cost <= 2*empty+3
            if row[-1] == "L":
                r = size+1
                assert (r-1)+(r-2) == 2*r-3
            counts[row[-1]] += 1
    assert all(counts[t] for t in "LUE")
    print("mirror sequences, 1 through 10 pairs by last state:", sorted(counts.items()))


if __name__ == "__main__":
    site_margins()
    budget()
    euler()
    tuples()
