"""Exact regular-five extension and odd-packing census at 189."""
from collections import Counter
from itertools import combinations, permutations

R = (6, 12, 24, 17, 3)
# One vertex dominates R, the other loses to R and beats the first.
PAIR = tuple(x | 64 for x in R)+(31, 32)


def check(x):
    if not x:
        raise ArithmeticError("induced-core census failed")


def bits(s):
    while s:
        b = s & -s
        yield b.bit_length()-1
        s -= b


def converse(t):
    return tuple(((1 << len(t))-1) ^ (1 << i) ^ row for i, row in enumerate(t))


def extend(t, mask):
    # The last vertex beats exactly the subset mask.
    return tuple(a + ((1 - (mask >> i & 1)) << len(t))
                 for i, a in enumerate(t)) + (mask,)


def ends(t):
    """Number of ordered paths on each subset with prescribed last vertex."""
    dp = [{} for _ in range(1 << len(t))]
    for i in range(len(t)):
        dp[1 << i][i] = 1
    for s, row in enumerate(dp):
        for i, a in row.items():
            for j in bits(t[i] & ~s):
                target = dp[s | (1 << j)]
                target[j] = target.get(j, 0) + a
    return dp


def hamilton(t):
    return sum(ends(t)[-1].values())


def extensions(t):
    """Price all extensions by independently counting the two arms."""
    n = len(t)
    full = (1 << n)-1
    left, right = ends(t), ends(converse(t))
    w = [[0]*n for _ in range(n)]
    for s in range(1, full):
        for i, a in left[s].items():
            for j, b in right[full ^ s].items():
                w[i][j] += a*b
    for mask in range(1, full):
        before, after = tuple(bits(full ^ mask)), tuple(bits(mask))
        h = sum(left[full].get(i, 0) for i in before)
        h += sum(right[full].get(j, 0) for j in after)
        h += sum(w[i][j] for i in before for j in after)
        yield mask, h


def cycles(t):
    # Directed odd cycles up to rotation, with multiplicity by support.
    bank = Counter()
    for k in range(3, len(t)+1, 2):
        for sub in combinations(range(len(t)), k):
            support = sum(1 << i for i in sub)
            for tail in permutations(sub[1:]):
                if all(t[i] >> j & 1 for i, j in zip((sub[0],)+tail, tail+(sub[0],))):
                    bank[support] += 1
    a = sum(bank.values())
    b = sum(bank[x]*bank[y] for x, y in combinations(bank, 2) if not x & y)
    check(1+2*a+4*b == hamilton(t))
    return a, b, 1+3*a+9*b


def check_first_moves():
    check(hamilton(R) == 15 and cycles(R) == (7, 0, 22))
    check(hamilton(PAIR) == 135)
    check(min(h for _, h in extensions(PAIR)) == 255)
    forms = Counter()
    for m, h in extensions(R):
        t = extend(R, m)
        check(hamilton(t) == h)
        transitions = sum((m >> i & 1) and not (m >> ((i+2) % 5) & 1) for i in range(5))
        check(cycles(t)[1] == transitions > 0)
        forms[h, transitions] += 1
        # Rotate directly or first take the converse and negate names.
        images = set()
        for s in range(5):
            images.add(sum((m >> ((i+s) % 5) & 1) << i for i in range(5)))
            images.add(sum(((31 ^ m) >> ((s-i) % 5) & 1) << i for i in range(5)))
        check(len(images & {1, 3, 5}) == 1)
    check(forms == {(33, 1): 10, (41, 2): 10, (43, 1): 10})
    print("one-vertex moves", dict(forms))


def classify(t):
    # The unique induced R must be preserved by every isomorphism.
    check(tuple(a & 31 for a in t[:5]) == R)
    copies = [s for s in combinations(range(8), 5)
              if all(sum(t[i] >> j & 1 for j in s) == 2 for i in s)]
    check(copies == [(0, 1, 2, 3, 4)])
    classes = []
    for sign, v in [(1, t), (-1, converse(t))]:
        orbit = set()
        for a in range(5):
            for tail in permutations((5, 6, 7)):
                p = tuple((a+sign*i) % 5 for i in range(5))+tail
                orbit.add(tuple(sum((v[i] >> j & 1) << k for k, j in enumerate(p)) for i in p))
        check(len(orbit) == 30)
        classes.append(min(orbit))
    check(classes[0] != classes[1])
    return frozenset(classes)


def run():
    check_first_moves()
    layer = [(extend(R, m), hamilton(extend(R, m))) for m in (1, 3, 5)]
    census = Counter()
    witnesses = {}
    labels = {}
    stats = []
    for n in range(7, 11):
        total = 0
        next_layer = []
        minimum = None
        for t, h in layer:
            check((n+1)*h > 189)
            for mask, v in extensions(t):
                total += 1
                if minimum is None or v < minimum:
                    minimum = v
                if v > 189:
                    continue
                u = extend(t, mask)
                check(v == hamilton(u))
                next_layer.append((u, v))
                if v == 189:
                    check(n == 8)
                    row = cycles(u)
                    census[row] += 1
                    witnesses.setdefault(row, u)
                    check(labels.setdefault(row, classify(u)) == classify(u))
        info = (total, len(next_layer), minimum, sum(h == 189 for _, h in next_layer))
        print(n, *info)
        stats.append(info)
        layer = next_layer
    check(not layer)
    check(stats == [(186, 186, 57, 0), (23436, 298, 99, 15), (75692, 19, 171, 0),
                    (9690, 0, 285, 0)])
    check(census == {(72, 11, 316): 6, (66, 14, 325): 6, (62, 16, 331): 3})
    check(len(set().union(*labels.values())) == 6)
    print(dict(census))
    print(witnesses)


if __name__ == "__main__":
    run()
