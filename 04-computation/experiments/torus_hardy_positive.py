"""Exact finite checks for the Hardy mirrors, positive, colors and synchronized notes.

Run from repository root with python3 -B. No numerical oscillatory sums
or random draws. These checks do not test the unbounded Hardy inequality.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


def margins():
    s, b, a = F("1.0837"), F("3.5025"), F("1.64")
    length = 2 * a + 2 * s - b
    assert F("1.5") < length <= 3
    h = min(F(1, 2), length / 4)
    checks = []
    for i in range(9980, 10837):
        lo, hi = F(i, 10000), F(i + 1, 10000)
        alpha = max(F(".031"), hi - 1 + F(".00001"))
        checks.append(((1 - hi + alpha) / 2, (55 * lo - 13 * b) / 84 - 2 * alpha,
                       lo / 4 - 2 * alpha, b - F(9, 4) - s - 2 * alpha,
                       b / 2 - s - 2 * alpha - F(1, 2), h - 5 * alpha))
    minima = [min(col) for col in zip(*checks)]
    minima.append(F(1, 2) - a / 28 - s * F(57, 140))
    assert len(checks) == 857 and hi == s and min(minima) > 0
    print("rows", len(checks), "min width", h)
    print("minimum slack (length, Bourgain, 2nd derivative, F, mass, 5 alpha, k=5)")
    print(*minima)

    p = 2 + 4 * s
    slope = F(5, 114) / (7 - p)
    signed = (160 - p) / 80
    assert 2 + F(280, 57) + F(10, 114) == 7
    assert (p, slope, signed) == (F(15837, 2500), F(6250, 94791), F(384163, 200000))
    assert (F("6.44") - 3) * F(27, 208) < F(1, 2)
    # Enclosure in 05-knowledge/results/cassidy_tournament_20261229/angle.out
    low = 2 * (1 - F("0.996939139550014668371844851366"))
    high = 2 * (1 - F("0.996939139550014668371844851365"))
    assert F("6.42764544") < p + low / slope < p + high / slope < F("6.42764545")
    y = high / F("76.84")
    assert (80 - p / 2) * y < low and F(157, 2) * y - F(1, 2) < low
    print("site exponent", p, "slope", slope, "model signed exponent", signed)
    print("fixed budget threshold in (6.42764544, 6.42764545)")
    print("high endpoint denominator 76.84: both terms have strict slack")
    for beta in (low, high):
        sigma = F(3, 4) - (1 + beta) / 320
        tau = 2 * sigma - 1
        assert F(".4937117") < tau < F(".4937118")
        for j in range(2, 161):
            assert j * sigma - (j - 1) * tau == 1 + (j - 2) * (1 - sigma)
            assert F(3 * j, 4) - F(j - 1, 2) == F(j + 2, 4)
    print("thinning exponents checked through multiplicity 160")


def mirrors():
    total = 0
    first = None
    for size in range(1, 12):
        r = size + 1
        for chars in product("LEU", repeat=size):
            w = "".join(chars)
            if "LU" in w:
                continue
            total += 1
            runs = sum(v != "E" and (i == 0 or w[i-1] != v) for i, v in enumerate(w))
            e, extensions = w.count("E"), w.count("LE") + w.count("EU")
            assert runs == (w[0] == "U") + (w[-1] == "L") + extensions
            used = set()
            for i in range(size - 1):
                if w[i:i+2] == "LE":
                    extra, partner, neighbor = 2*r-2-(i+1), i, 2*r-2-i
                elif w[i:i+2] == "EU":
                    extra, partner, neighbor = i, 2*r-2-(i+1), i+1
                else:
                    continue
                assert extra + partner == 2*r-3 and abs(extra - neighbor) == 1
                assert extra not in used and w[min(extra, 2*r-2-extra)] == "E"
                used.add(extra)
            assert len(used) == extensions
            old = runs + (w[0] != "U") + 2*(w[-1] == "E") + (w[-1] == "U") + 4*e
            cost = old - 2*extensions
            assert cost == 2 + 4*e + (w[-1] == "E") - extensions <= 2 + 5*e
            if old > 2 + 5*e and first is None:
                first = w, old, cost, 2 + 5*e
    assert total == 75023 and first == ("LE", 8, 6, 7)
    print("mirror words avoiding LU, lengths 1..11:", total)
    print("first old accounting above 2+5e (word, old, new, cap):", *first)


def r2(n):
    def count(x):
        y = isqrt(n - x*x)
        return (1 + (x != 0)) * (1 + (y != 0)) * (y*y == n - x*x)
    return sum(count(x) for x in range(isqrt(n)+1))


def positive():
    # All assignments on five eligible primes, rational test probabilities.
    # Tags model arbitrary real coefficient slots independent of the indicators.
    primes = (29, 37, 41, 53, 61)
    q = [F(1, k) for k in range(5, 10)]
    masks = range(1 << len(q))
    supports = [[i for i in range(len(q)) if m & (1 << i)] for m in masks]
    labels = [prod(primes[i] for i in indices) for indices in supports]
    weights = [r2(n) for n in labels]
    assert all(w == 4 * 2**len(indices) for w, indices in zip(weights, supports))
    tags = [w * F(1 + n % 13, 1 + n % 7) for w, n in zip(weights, labels)]
    forced = [sum(tags[m] for m in masks if (m & d) == d) for d in masks]
    mean = [F(0) for m in masks]
    joint = [[F(0) for m in masks] for n in masks]
    mass = 0
    for state in masks:
        prob = prod(q[i] if i in supports[state] else 1 - q[i] for i in range(len(q)))
        mass += prob
        x = [int(i in supports[state]) / q[i] for i in range(len(q))]
        factors = [prod(x[i] for i in indices) for indices in supports]
        centered = sum(forced[d] * prod(x[i]-1 for i in supports[d]) for d in masks if d)
        assert sum(t * z for t, z in zip(tags, factors)) == forced[0] + centered
        for m in masks:
            mean[m] += prob * factors[m]
            for n in masks:
                joint[m][n] += prob * factors[m] * factors[n]
    assert mass == 1 and all(t == 1 for t in mean)
    for m in masks:
        for n in masks:
            assert joint[m][n] == prod(1/q[i] for i in supports[m & n])
            assert (joint[m][n] == 1) == (m & n == 0)
    for qi in q:
        for j in range(2, 161):
            assert qi * (1/qi - 1)**j + (1-qi) <= 2 * qi**(1-j)
    print("prime assignments", len(masks), "actual r2 slots", len(labels),
          "joint tests", len(masks)**2)
    print("disjoint vs shared 29, expected multiplier:", joint[1][2], joint[1][1])
    # Inverse Euler term at the balanced dilation, including 2 and 5.
    for j in range(11):
        n = (80 * 2000)**j
        assert n == 20**(4*j) == 2**(8*j) * 5**(4*j)
        assert sum(1 for i in range(4*j+1) if n % 5**i == 0) == 4*j+1
        if j <= 2:
            assert r2(n) == 4*(4*j+1)
    print("balanced dilations j=0..10, direct r2 check j=0..2")


def colors():
    # Finite rational model. Prime i can be unused or assigned color 1 or 2.
    # The test quantities come from small positive and signed coefficient lists.
    probs = (F(1, 3), F(1, 4), F(1, 5), F(1, 6), F(1, 7))
    states = list(product(range(3), repeat=len(probs)))
    assert len(states) == 243
    def probability(s):
        return prod(q if h else 1-2*q for h, q in zip(s, probs))
    law = [probability(s) for s in states]
    assert sum(law) == 1

    def quantities(s):
        for color in (1, 2):
            indices = [i for i, h in enumerate(s) if h == color]
            for a in (1 + len(indices), 1 + abs(sum((-2)**i for i in indices))):
                yield F(a)
                yield F(1, a)

    rows = [list(quantities(s)) for s in states]
    means = [sum(a*b for a, b in zip(law, col)) for col in zip(*rows)]
    assert means[1] <= 1/sum(probs)
    weights = [F(1, i*i) for i in range(1, len(means)+1)]
    def conditional(prefix):
        return sum(b * sum(w*y/u for w,y,u in zip(weights, row, means))
                   for s,b,row in zip(states, law, rows) if s[:len(prefix)] == prefix
                   ) / probability(prefix)
    prefix = ()
    assert conditional(prefix) == sum(weights)
    for q in probs:
        options = [conditional(prefix+(h,)) for h in range(3)]
        parent = conditional(prefix)
        assert parent == (1-2*q)*options[0] + q*(options[1]+options[2])
        prefix += (options.index(min(options)),)
        assert conditional(prefix) <= parent
    assert all(w*y <= u*sum(weights) for w,y,u in zip(weights, quantities(prefix), means))
    print("toy conditional means: 243 colorings, 8 terms, deterministic branch", *prefix)


def synchronized():
    # Rational finite shift model. Keep also the slots with exponents 2
    # to test the factor inverse, including cancellation of repeated primes.
    ell = (1009, 1013, 1021)
    lam = [F(2, x) for x in ell]  # toy amplitudes small enough for Taylor
    q = [F(1, 2), F(1, 3), F(1, 4)]
    r, delta = 8, F(1, 3)
    domain = list(product(range(3), repeat=3))

    def vec(prefix):
        coeff = [l * prefix[i] / q[i] if i < len(prefix) else l
                 for i, l in enumerate(lam)]
        return {e: (0 if max(e) > 1 else prod(x**d for x, d in zip(coeff, e)))
                for e in domain}

    def shift(v, i):
        return {e: (v[e[:i] + (e[i]-1,) + e[i+1:]] if e[i] else 0) for e in domain}

    f = vec(())
    def moment(v, p):
        return sum(abs(v[e]-f[e])**p + abs(delta*v[e])**p for e in domain)**(r//p)

    for i in range(3):
        c = lam[i] / (1-lam[i])
        assert (1+2*c/(delta*q[i]))**(r-2) <= 2
        for prefix in product(range(2), repeat=i):
            g = vec(prefix)
            one = shift(g, i)
            two = shift(one, i)
            update = {e: lam[i]*one[e] - lam[i]**2*two[e] for e in domain}
            children = [vec(prefix+(bit,)) for bit in (0, 1)]
            for bit, child in enumerate(children):
                assert all(child[e] == g[e] + (bit/q[i]-1)*update[e] for e in domain)
            for p in (2, 4, 8):
                lhs = (1-q[i])*moment(children[0], p) + q[i]*moment(children[1], p)
                assert lhs <= moment(g, p) * (1+4*r*(r-1)*c*c/(q[i]*delta**2))

    for n in (2**48, 2**96, 2**192):
        u = n.bit_length()
        b, k = n//u, u**10
        groups = b*b//k
        assert 2*u <= groups and groups*k <= b*b
        assert (1+F(1,u*u))**(2*u)-1 <= F(3,u)
    a, b = F(1, 10), F(4, 15)
    assert (a/b, 2+2/b) == (F(3, 8), F(19, 2))
    assert 2+2/b+4*(F(1, 2)-a/b) == 10
    p0 = 2 + 1/(F(131, 208)-F(1, 2))
    assert p0 == F(262, 27) and (10-p0)/p0 == F(4, 131)
    print("shift model: 14 updates, 21 conditional norm tests at r=8 and p=2,4,8")
    print("3 group sizes and product errors checked, cap threshold", p0,
          "excess at 10", (10-p0)/p0)


if __name__ == "__main__":
    margins()
    mirrors()
    positive()
    colors()
    synchronized()
