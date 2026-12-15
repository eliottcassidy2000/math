"""Encode actual winner paths by distinct, colored, decreasing dyadic scales."""
from collections import defaultdict, Counter
from itertools import product
from math import gcd, comb
from random import Random

stats = Counter()


def rows(w):
    a = [tuple(w)]
    while len(a[-1]) > 1:
        v = a[-1]
        a.append(tuple(abs(x-y) for x, y in zip(v, v[1:])))
    return a


def bounds(n, k):
    g = sum(comb(n, j)*14**j for j in range(min(n, k)+1))
    return g, (g-1)//7


def check(a, t, reps, generic, core=None):
    # Core is an optional triple (left, right, modulus) at time zero.
    for i, j in zip(reps, reps[1:]):
        if generic:
            assert gcd(*a[t][i:j+1]) == 1
        else:
            e = a[t][i]
            assert a[t][j] == e and any(v % e for v in a[t][i:j+1])
    paths, payments = {}, {}
    for x in reps:
        path = [x]
        paid = []
        for u in range(t):
            i = path[-1]
            l, r = a[t-u-1][i:i+2]
            assert l != r
            path.append(i+(l < r))
            paid.append(min(l, r))
        paths[x], payments[x] = path, paid

    def free(group, n):
        U = (1 << n)-1
        assert U <= t and max(group)-min(group) <= U
        if not n:
            assert len(group) == 1
            return {group[0]: ((), 0)}
        d = 1 << (n-1)
        base = min(group)
        children = defaultdict(list)
        out = {}
        for x in group:
            if any(payments[x][d-1:U]):
                children[(x-base)//d].append(x)
                continue
            h = a[t-U][paths[x][U]]
            assert h == a[t-d+1][paths[x][d-1]]
            if not generic and h == a[t][x]:
                assert not out
                out[x] = ((), 0)
                continue
            lo = paths[x][d-1]
            assert all(v % h == 0 for v in a[t-U][lo:lo+d+1])
            j = (lo-base)//(d+1)
            z = base+(j+1)*(d+1)-1
            assert j < 3 and lo <= z <= lo+d
            children[2+2*j+(paths[x][U] > z)].append(x)
        for label, members in children.items():
            if label < 2:
                for x, (word, tail) in free(members, n-1).items():
                    out[x] = (((n-1, label),)+word, tail)
            else:
                sites = [paths[x][U] for x in members]
                l, r = min(sites), max(sites)
                q = a[t-U][l if label % 2 == 0 else r]
                if len({a[t-U][i] for i in sites}) > 1:
                    stats['mixed heights'] += 1
                assert all(v % q == 0 for v in a[t-U][l:r+1])
                for x, (word, tail) in inside(members, U, l, r, q).items():
                    if word:
                        (i, ray), *rest = word
                        out[x] = (((i, 2+2*(label-2)+ray), *rest), tail)
                    else:
                        assert generic
                        out[x] = ((), label-2)
        return out

    def inside(group, U, l, r, q):
        cut = a[t-U]
        assert q >= 2 and (generic or q > a[t][group[0]])
        while l and cut[l-1] % q == 0:
            l -= 1
        while r+1 < len(cut) and cut[r+1] % q == 0:
            r += 1
        out = {}
        children = defaultdict(list)
        for x in group:
            assert l <= paths[x][U] <= r
            for u in range(U-1, -1, -1):
                i = paths[x][u]
                j = i+U-u
                if l <= i and j <= r:
                    continue
                assert payments[x][u] % q
                assert (i == l-1) ^ (j == r+1)
                right = int(j > r)
                delta = x+U-r-1 if right else l-1-x
                assert 0 <= delta <= u
                k = (delta+1).bit_length()-1
                children[k, right].append(x)
                stats['exits'] += 1
                break
            else:
                assert generic and not out
                out[x] = ((), 0)
        for label, members in children.items():
            for x, (word, tail) in free(members, label[0]).items():
                out[x] = ((label,)+word, tail)
        return out

    if core is None:
        n = (t+1).bit_length()-1
        assert 2**n-1 == t
        marks = free(reps, n)
    else:
        n = t.bit_length()
        marks = inside(reps, t, *core)
    assert len(set(marks.values())) == len(marks) == len(reps)
    for x, (word, tail) in marks.items():
        assert len(word) <= sum(v > 0 for v in payments[x])
        assert 0 <= tail < (6 if generic else 1)
        height = n
        for k, color in word:
            assert 0 <= k < height and 0 <= color < 14
            height = k
        stats['max code'] = max(stats['max code'], len(word))
        stats['coded paths'] += 1
    stats['families'] += 1


def probe(w):
    a = rows(w)
    stats['tapes'] += 1
    for t in range(1, (len(w)+1)//2+1):
        row = a[t]
        for generic in (False, True):
            lists = defaultdict(list)
            for x, e in enumerate(row):
                if e < 2:
                    continue
                group = lists[None if generic else e]
                if group:
                    g = gcd(*row[group[-1]:x+1])
                    if (g != 1 if generic else g == e):
                        continue
                group.append(x)
            for group in lists.values():
                if (t+1) & t == 0:
                    sub = [x for x in group if x-group[0] <= t]
                    check(a, t, sub, generic)
                s = group[0]
                for j in reversed(range(t)):
                    s += a[j][s] < a[j][s+1]
                q = a[0][s]
                if q <= row[group[0]] and not generic:
                    continue
                r = s
                while r+1 < len(w) and not w[r+1] % q:
                    r += 1
                sub = []
                for x in group:
                    y = x
                    for j in reversed(range(t)):
                        y += a[j][y] < a[j][y+1]
                    if s <= y <= r:
                        sub.append(x)
                check(a, t, sub, generic, (s, r, q))


if __name__ == "__main__":
    for size in range(3, 8):
        for w in product((0, 1, 3, 4), repeat=size):
            probe(w)
    rng = Random(14003)
    for _ in range(200):
        probe([rng.randrange(45) for i in range(31)])
    # Small sparse tapes with divisible subintervals.
    for _ in range(100):
        probe([rng.choice((0, 0, 0, 1, 4, 8, 12)) for i in range(31)])
    a = rows([65,45,30,18,9,3,0,0,3,6,0,0,0,0,1,1,1])
    assert a[7][:8] == (2,0,3,3,3,0,3,2)
    check(a, 7, [0,2,7], True)
    assert stats['mixed heights']
    for n in range(1, 10):
        for k in range(1, n+1):
            g, f = bounds(n, k)
            assert g == sum(14**m.bit_count() for m in range(1 << n) if m.bit_count() <= k)
            assert f == 2*sum(bounds(i, k-1)[0] for i in range(n))
    print(dict(stats))
    for n in (14, 24, 32, 64):
        print(n, *(bounds(n, k) for k in (1, 2, 3)))
