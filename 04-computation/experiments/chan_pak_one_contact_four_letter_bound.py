"""Exact sanity checks for one contact beside a free two-apex chain."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product


def check(ok):
    if not ok:
        raise ArithmeticError("one-contact check failed")


def forward(i, j, mask):
    if i > j:
        return not forward(j, i, mask)
    return not ((mask >> (j*(j-1)//2+i)) & 1)


@lru_cache(None)
def partitions(size, mask, k):
    # All ordered path covers, including empty parts.
    ans = []
    for p in permutations(range(size)):
        cuts = {i for i in range(1, size) if not forward(p[i-1], p[i], mask)}
        for mids in combinations_with_replacement(range(size+1), k-1):
            if cuts.issubset(mids):
                ends = (0,)+mids+(size,)
                ans.append(tuple(p[i:j] for i, j in zip(ends, ends[1:])))
    return ans


def direct(parts):
    adj = []
    tags = []
    for chars, mask in parts:
        n = len(adj)
        for i, x in enumerate(chars):
            adj.append(0)
            tags.append(x)
            for j in range(n+i):
                if j < n or forward(j-n, i, mask):
                    adj[j] |= 1 << (n+i)
                else:
                    adj[-1] |= 1 << j
    n = len(adj)
    adj.extend((1 << (n+1), 0))
    for i, x in enumerate(tags):
        for a in (0, 1):
            if x & (2 >> a):
                adj[n+a] |= 1 << i
            else:
                adj[i] |= 1 << (n+a)

    @lru_cache(None)
    def finish(i, left):
        if not left:
            return 1
        can = adj[i] & left
        ans = 0
        while can:
            bit = can & -can
            ans += finish(bit.bit_length()-1, left-bit)
            can -= bit
        return ans

    return sum(finish(i, (1 << (n+2))-1-(1 << i)) for i in range(n+2))


def gaps(parts, marked=None):
    # Optionally prescribe both neighbors of a, ignoring the corresponding arcs.
    total = 0
    for alpha in (0, 1):
        counts = {(marked is None or alpha != 0, None, False): 1}
        offset = 0
        for chars, mask in parts:
            transitions = Counter()
            for x, y, z in partitions(len(chars), mask, 3):
                def good(slot, apex, start):
                    if not slot:
                        return None
                    i = slot[0 if start else -1]
                    if marked is not None and apex == 0:
                        return i+offset == marked[int(start)]
                    return bool(chars[i] & (2 >> apex)) == start

                transitions[good(x, alpha, False), good(y, alpha, True),
                            good(y, 1-alpha, False), good(z, 1-alpha, True)] += 1
            nxt = Counter()
            for (x, y, z), v in counts.items():
                for (a, b, c, d), mult in transitions.items():
                    if y is None and b is False or not z and d is False:
                        continue
                    nxt[x if a is None else a, y if c is None else c,
                        z or d is not None] += v*mult
            counts = nxt
            offset += len(chars)
        for (x, y, z), v in counts.items():
            if x and (y or y is None and alpha == 0 and marked is None):
                if marked is None or alpha == 0 or z:
                    total += v
    return total


def board(C, w, D):
    return [C]+[((d,), 0) for d in w]+[D]


def delta(C, w, D, count=gaps):
    # Marked contact u=0.
    def h(x):
        tags, mask = C
        left = (((tags[0] & 1) + 2*x,)+tags[1:], mask)
        return count(board(left, w, D))
    return h(1)-h(0)


def test_small(C, D, n):
    gains = {}
    for w in product(range(4), repeat=n):
        d = delta(C, w, D)
        check(d == delta(C, w, D, direct))
        gains[w] = d
    for y in product(range(2), repeat=n):
        row = board(C, y, D)
        coeff = []
        for i in range(n):
            t = len(C[0])+i
            coeff.append(gaps(row, (t, 0))+gaps(row, (0, t)))
        for x in product(range(2), repeat=n):
            w = tuple(2*a+b for a, b in zip(x, y))
            check(gains[w] == gains[y]-sum(a*b for a, b in zip(x, coeff)))
    cubic = sum((-1)**(3-i-j-k)*gains[(2*i, j, k)+(0,)*(n-3)]
                for i, j, k in product(range(2), repeat=3))
    check(cubic > 0)
    print("direct pairs", len(gains), "cubic coefficient", cubic)


def test_long(C, D, w):
    p = sum(Q(2, 3)**j*b/3 for j, b in enumerate(w))
    q = sum(Q(1, 2)**(len(w)-j)*(1-b) for j, b in enumerate(w))
    a, cm = C
    b, dm = D
    left = 0
    right = 0
    for first, mid, last in partitions(len(a), cm, 3):
        if mid and mid[0] == 0:
            left += (a[last[0]] & 1) if last else p
        if last and last[0] == 0:
            left += (a[mid[0]] & 1) if mid else p
    for x, z in partitions(len(b), dm, 2):
        right += 1-(b[x[-1]] & 1) if x else q
    G = left*right
    r, s = w.index(1), len(w)-1-w[::-1].index(0)
    check(G > 0 and s-r >= 32)
    parts = board(C, w, D)
    coeff = []
    for i in range(r+16, s-15):
        t = len(a)+i
        L, N = gaps(parts, (t, 0)), gaps(parts, (0, t))
        base = G*3**i*2**(len(w)-1-i)
        check(abs(L/base-1) < Q(1, 100))
        check(N/base <= Q(12, 3**(i-r)))
        check(abs((L+N)/base-1) < Q(1, 25))
        coeff.append(L+N)
    check(all(x > 2*y for x, y in zip(coeff[2:], coeff)))
    print("length", len(w), "checked coefficients", len(coeff))


def test_zero_run():
    # The square-root argument absorbs a bounded suffix into D.
    for C in [((0,), 0), ((1,), 0), ((1, 0, 2), 2), ((0, 2, 2), 2)]:
        for D in [((0, 0), 0), ((1, 2, 3), 2), ((3, 1, 0, 0), 19)]:
            constants = set()
            for m in (6, 13):
                parts = board(C, (0,)*m, D)
                for i in range(1, m-1):
                    j = len(C[0])+i
                    A = Q(gaps(parts, (j, 0)), 2**i)
                    B = Q(gaps(parts, (0, j)), 2**(m-i-1))
                    check(A > 0 and B >= 0)
                    constants.add((A, B))
            check(len(constants) == 1)
    print("zero-run coefficients passed")


def run():
    test_zero_run()
    small = ((0,), 0)
    empty = ((), 0)
    cycle = ((1, 0, 2), 2)
    test_small(small, empty, 3)
    test_small(cycle, small, 3)
    test_small(small, cycle, 3)
    for C, D in ((small, empty), (cycle, cycle), (((0, 1, 2, 3), 13), cycle)):
        for w in ('10'*33, '0'*10+'1'*42+'0'+'1'*7, '1'+'0'*60+'1'*9):
            test_long(C, D, tuple(map(int, w)))


if __name__ == '__main__':
    run()
