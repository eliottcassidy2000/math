"""Unlabelled Royle correspondence via primitive Walsh matrices, n through six."""
from functools import lru_cache
from itertools import combinations, permutations
from collections import Counter
from math import prod


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


@lru_cache(None)
def pairs(n):
    return tuple(combinations(range(n), 2))


def bit(n, i, j):
    return 1 << pairs(n).index((min(i, j), max(i, j)))


def win(t, i, j):
    n, m = t
    return bool(m & bit(n, i, j)) == (i < j)


def catalog(n):
    actions = [[(bit(n, p[i], p[j]), p[i] > p[j]) for i, j in pairs(n)]
               for p in permutations(range(n))]
    all_t, seen, graph = {}, set(), {}
    for m in range(1 << len(pairs(n))):
        if m not in all_t:
            for a in actions:
                z = sum(b for j, (b, rev) in enumerate(a) if (m >> j & 1) != rev)
                all_t[z] = (n, m)
        if m in seen:
            continue
        orbit = {}
        even = True
        for a in actions:
            z = sum(b for j, (b, _) in enumerate(a) if m >> j & 1)
            s = (-1)**sum(rev for j, (_, rev) in enumerate(a) if m >> j & 1)
            even &= orbit.setdefault(z, s) == s
        seen.update(orbit)
        if even:
            graph[m] = orbit
    return all_t, graph


CAN = {0: {0: (0, 0)}}


def sub(t, v):
    return CAN[len(v)][sum(1 << k for k, (i, j) in enumerate(pairs(len(v)))
                           if win(t, v[i], v[j]))]


@lru_cache(None)
def join(t, u):
    n, m = t[0], u[0]
    return CAN[n+m][sum(1 << k for k, (i, j) in enumerate(pairs(n+m))
                        if (win(t, i, j) if j < n else i < n or win(u, i-n, j-n)))]


def components(n, arc):
    reach = [{i} | {j for j in range(n) if i != j and arc(i, j)} for i in range(n)]
    for i in range(n):
        for r in reach:
            if i in r:
                r.update(reach[i])
    return sorted({tuple(j for j in sorted(reach[i]) if i in reach[j]) for i in range(n)},
                  key=lambda c: -len(reach[c[0]]))


def word(t):
    return tuple(sub(t, c) for c in components(t[0], lambda i, j: win(t, i, j)))


def lyndon(w):
    return all(w < w[i:] for i in range(1, len(w)))


def factors(w):
    out = []
    while w:
        i = max(i for i in range(1, len(w)+1) if lyndon(w[:i]))
        out.append(w[:i])
        w = w[i:]
    check(out == sorted(out, reverse=True))
    return out


def partitions(v, first=True):
    if not v:
        yield ()
        return
    for size in range(1, len(v)+1):
        for s in combinations(v, size):
            if first and 0 not in s:
                continue
            for rest in partitions(tuple(x for x in v if x not in s), False):
                yield (s,) + rest


@lru_cache(None)
def primitive(w):
    row = Counter()
    if len(w) == 1:
        t = w[0]
        for part in partitions(tuple(range(t[0]))):
            u = (0, 0)
            for s in part:
                u = join(u, sub(t, s))
            row[u] += (-1)**(len(part)-1)
    else:
        i = next(i for i in range(1, len(w)) if lyndon(w[i:]))
        check(lyndon(w[:i]))
        for t, a in primitive(w[:i]).items():
            for u, b in primitive(w[i:]).items():
                row[join(t, u)] += a*b
                row[join(u, t)] -= a*b
    return {k: v for k, v in row.items() if v}


def determinant(a):
    a = [r[:] for r in a]
    d, s = 1, 1
    for i in range(len(a)-1):
        if not a[i][i]:
            j = next((j for j in range(i+1, len(a)) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            s = -s
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                a[j][k] = (a[i][i]*a[j][k]-a[j][i]*a[i][k])//d
        d = a[i][i]
    return s*a[-1][-1] if a else 1


def match(a, prime):
    ids, results = list(range(len(a))), []
    a = [[x % prime for x in r] for r in a]
    while ids:
        for i, r in enumerate(a):
            if not r[0]:
                continue
            b = [v[1:] for j, v in enumerate(a) if j != i]
            if determinant(b) % prime:
                results.append(ids.pop(i))
                a = b
                break
        else:
            raise ArithmeticError("no pivot")
    return results


@lru_cache(None)
def stats(t):
    h = c = 0
    for p in permutations(range(t[0])):
        if all(win(t, i, j) for i, j in zip(p, p[1:])):
            h += 1
            c += p[0] == 0 and len(p) > 1 and win(t, p[-1], 0)
    return h, c


def exponent(d):
    check(d and not abs(d) & (abs(d)-1))
    return abs(d).bit_length()-1


def smith_at_two(a):
    """Use odd units in the localization at two. Keep all numerators integral."""
    vals = []
    while a:
        v, i, j = min(((abs(x) & -abs(x)).bit_length()-1, i, j)
                      for i, row in enumerate(a) for j, x in enumerate(row) if x)
        vals.append(v)
        a = [[(r[k]*a[i][j]-r[j]*a[i][k]) >> v
              for k in range(len(a)) if k != j] for y, r in enumerate(a) if y != i]
        # Dividing each nonzero row by its odd gcd controls coefficient growth.
        from math import gcd
        for r in a:
            g = gcd(*r)
            g //= g & -g
            r[:] = [x//g for x in r]
    return vals


def power_matching(matrix):
    def extend(row, seen):
        for j, x in enumerate(matrix[row]):
            if not x or abs(x) & (abs(x)-1) or j in seen:
                continue
            seen.add(j)
            if j not in assigned or extend(assigned[j], seen):
                assigned[j] = row
                return True
        return False

    assigned = {}
    return all(extend(i, set()) for i in range(len(matrix)))


def main():
    totals, powers, images_of, reverse = [1], [0], {}, {}
    for n in range(1, 7):
        CAN[n], graph = catalog(n)
        ts = sorted(set(CAN[n].values()))
        gs = sorted(graph)
        totals.append(len(ts))
        check(len(ts) == len(gs))
        M = {t: {g: sum(s*(-1)**((z & ~t[1]).bit_count()) for z, s in graph[g].items())
                 for g in gs} for t in ts}
        d = exponent(determinant([list(M[t].values()) for t in ts]))
        words = sorted(word(t) for t in ts if lyndon(word(t)))
        cs = [g for g in gs if len(components(n, lambda i, j: g & bit(n, i, j))) == 1]
        path = sum(bit(n, i, i+1) for i in range(n-1))
        if n % 2:
            g = next(g for g in cs if path in graph[g])
            cs.insert(0, cs.pop(cs.index(g)))
        check(len(words) == len(cs))
        B = []
        for w in words:
            z = primitive(w)
            v = {g: sum(a*M[t][g] for t, a in z.items()) for g in gs}
            check(all(v[g] == 0 for g in gs if g not in cs))
            B.append([v[g] for g in cs])
            h = sum(a*stats(t)[0] for t, a in z.items())
            expected = 1 if n == 1 else 2*stats(w[0])[1] if n % 2 and len(w) == 1 else 0
            check(h == expected)
            if n % 2 and n >= 3:
                check(abs(v[cs[0]]) == 2**(n-2)*h)
        powers.append(exponent(determinant(B)))
        check(d == sum(powers[j]*sum(totals[n-r] for r in range(j, n+1, j))
                       for j in range(1, n+1)))
        check(all(x % (1 << (n-1)) == 0 for r in B for x in r))
        small = [[x >> (n-1) for x in row] for row in B]
        check(power_matching(small))
        if n <= 5:
            vals = smith_at_two(small)
            check(sum(vals) + (n-1)*len(B) == powers[n])
            if n == 5:
                check(vals == [0, 0, 0, 1, 1, 2, 2, 3])
        for p in (3, 5):
            result = match(B, p)
            check(all(B[i][j] % p for j, i in enumerate(result)))
        print("size, total, connected, Walsh exponent, primitive exponent", n, len(ts), len(cs), d, powers[n])
        for j, i in enumerate(result):
            images_of[words[i]] = (n, cs[j])
            reverse[n, cs[j]] = words[i]
            if n == 5:
                print("word, graph, entry", words[i], cs[j], B[i][j])
        outputs = set()
        for t in ts:
            blocks = tuple(sorted(images_of[f] for f in factors(word(t))))
            outputs.add(blocks)
            u = (0, 0)
            for f in sorted((reverse[b] for b in blocks), reverse=True):
                for letter in f:
                    u = join(u, letter)
            check(u == t)
            check(prod(stats(a)[0] for b in blocks for a in reverse[b]) == stats(t)[0])
        check(len(outputs) == len(gs))


if __name__ == "__main__":
    main()
