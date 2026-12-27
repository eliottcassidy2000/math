"""Independent finite checks for the directed matrix and star identities (stdlib)."""
from functools import lru_cache
from itertools import permutations
from math import comb, factorial


def check(ok):
    if not ok:
        raise ArithmeticError("certificate mismatch")


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length()-1
        m -= b


def subsets(m):
    s = m
    while s:
        yield s
        s = (s-1) & m
    yield 0


def mat(bits_in, n, tournament=False):
    a = [0]*n
    for i in range(n):
        for j in range(i+1 if tournament else 0, n):
            if bits_in & 1:
                a[i] |= 1 << j
            elif tournament:
                a[j] |= 1 << i
            bits_in >>= 1
    return tuple(a)


def tiles(a):
    # forward orientation on every rail, including rails marked zero
    n = len(a)
    b = [1 << (i+1) for i in range(n)] + [0]
    c = b.copy()
    for i in range(n):
        for j in range(i+1, n):
            for page, forward in ((b, a[i] >> j & 1), (c, 1-(a[j] >> i & 1))):
                tail, head = (i, j+1) if forward else (j+1, i)
                page[tail] |= 1 << head
    return tuple(b), tuple(c)


def check_tiles(a, full):
    b, c = tiles(a)
    d = sum(1 << i for i, v in enumerate(a) if v >> i & 1)
    for i, row in enumerate(a):
        low = sum(1 << j for j in range(i) if c[i+1] >> j & 1)
        check(low | (d & (1 << i)) | ((b[i] >> 1) & (-2 << i)) == row)
    check((b == c and d == 0) == all(row & (1 << i) == 0 and all(
        ((row >> j) ^ (a[j] >> i)) & 1 for j in range(i))
        for i, row in enumerate(a)))
    for s in subsets(full):
        keep = list(bits(s))
        restricted = tuple(sum(((a[i] >> j) & 1) << k
                               for k, j in enumerate(keep)) for i in keep)
        for page, small in zip((b, c), tiles(restricted)):
            for i, u in enumerate(keep):
                for j in range(i, len(keep)):
                    check((page[u] >> (keep[j]+1)) & 1 == (small[i] >> (j+1)) & 1)


def minors(a, alternating):
    @lru_cache(None)
    def value(rows, cols):
        if not rows:
            return 1
        b = rows & -rows
        ans = 0
        for j in bits(cols & a[b.bit_length()-1]):
            sign = -1 if alternating and (cols & ((1 << j)-1)).bit_count() % 2 else 1
            ans += sign * value(rows-b, cols-(1 << j))
        return ans
    return value


def hamilton(a):
    n = len(a)
    @lru_cache(None)
    def go(prev, unused):
        if not unused:
            return 1
        return sum(go(j, unused ^ (1 << j)) for j in bits(unused & a[prev]))
    ans = sum(go(i, ((1 << n)-1) ^ (1 << i)) for i in range(n))
    go.cache_clear()
    return ans if n else 1


def slots(a, x):
    """Full shore orders with the admissible star positions restored."""
    n = len(a)
    s = [0]*(n+2)
    for w in permutations(range(n)):
        free = int(not (x >> w[0] & 1)) + (x >> w[-1] & 1)
        forced = 0
        for i, j in zip(w, w[1:]):
            edge = a[i] >> j & 1
            if (x >> i & 1) and not (x >> j & 1):
                free += edge
                forced += 1-edge
            elif not edge:
                break
        else:
            for t in range(free+1):
                s[forced+t] += comb(free, t)
    return s


def decompose(a, x, tournament):
    n, full = len(a), (1 << len(a))-1
    y, star = full ^ x, full+1
    per = minors(a, False)
    complement = tuple((full ^ row) | (star if y >> i & 1 else 0)
                       for i, row in enumerate(a)) + (x | star,)
    det = minors(complement, True)
    counts = [0]*(n+2)
    positive = negative = 0
    weights = (0, 1, 60, -300, -720, -360) + (0,)*(n+2)
    for s in subsets(full):
        u = full ^ s
        d, e = det(u, u), det(u | star, u | star)
        if tournament:
            check(d > 0 and 2*e > d)
        counts[0] += d*per(s, s)
        for i in subsets(s & x):
            j = i.bit_count()
            for w in subsets(s & y):
                if w.bit_count() != j:
                    continue
                p = per(s ^ i, s ^ w)
                k = factorial(j)*p
                if j:
                    counts[j] += d*k
                counts[j+1] += e*k
                term = k*(weights[j]*d+weights[j+1]*e)
                if j <= 1:
                    positive += term
                else:
                    negative -= term
    check(counts == slots(a, x))
    check(sum(w*t for w, t in zip(weights, counts)) == positive-negative)
    if tournament:
        check(positive > 0 and negative >= 0)
        # Enumerate every partial matching in the Y-to-X return matrix.
        nu = max(i.bit_count() for i in subsets(y) for j in subsets(x)
                 if j.bit_count() == i.bit_count() and per(i, j))
        check(all(bool(c) == (r <= nu+1) for r, c in enumerate(counts)))
        check((negative > 0) == (nu >= 2))
    return counts, positive, negative


def top(a):
    n = len(a)
    full = (1 << n)-1
    t = [(full ^ ((2 << i)-1)) | sum(1 << (j+n) for j in range(n)
          if not a[j] >> i & 1) for i in range(n)]
    t.extend(row | ((full ^ ((2 << i)-1)) << n) for i, row in enumerate(a))
    top_count = factorial(n)*minors(a, False)(full, full)
    check(slots(t, full)[n+1] == top_count)
    coefs = [1]
    for i in range(n+1):
        coefs = [v-i*w for v, w in zip([0]+coefs, coefs+[0])]
    total = 0
    for j in range(1, n+2):
        block = (1 << j)-1
        z = [row | (block << (2*n)) if i < n else row for i, row in enumerate(t)]
        z.extend((full << n) | ((block ^ ((2 << i)-1)) << (2*n)) for i in range(j))
        total += coefs[j]*hamilton(z)
    check(total == factorial(n+1)*top_count)


if __name__ == '__main__':
    # Two missing pairs and one mutual pair cause a negative complement minor.
    check(minors((3,7,6), True)(7,7) == -1 and hamilton((4,0,1)) == 0)
    for n in range(1, 4):
        for m in range(1 << (n*n)):
            a = mat(m, n)
            check_tiles(a, (1 << n)-1)
            top(a)
            for x in range(1 << n):
                decompose(a, x, False)
        print(n, "binary matrices", 1 << (n*n), "all shore cuts and transitive probes OK")
    for n in range(1, 5):
        for m in range(1 << comb(n, 2)):
            a = mat(m, n, True)
            for x in range(1 << n):
                decompose(a, x, True)
        print(n, "tournaments", 1 << comb(n, 2), "all shore cuts and return degrees OK")
    for a, sign in [((22,92,24,113,96,71,5), 1), ((42,248,187,240,225,192,5,65), -1)]:
        s, u, v = decompose(a, 3, True)
        check(u-v == sign and v == 240*s[3] and u == s[1]+60*(s[2]-s[3]))
        print(len(a), "exterior", s[1:4], "gain/2", u, "-", v, "=", u-v)
