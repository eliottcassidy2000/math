"""Exact small controls for the two independent apex entropy bounds."""
from functools import reduce
from itertools import combinations, product
from math import comb
from operator import xor


def board(u, v, direction):
    n = len(u)
    rows = [(1 << n) - (2 << i) for i in range(n)] + [0, 0]
    for a, word in enumerate((u, v), n):
        for i, win in enumerate(word):
            if win:
                rows[a] |= 1 << i
            else:
                rows[i] |= 1 << a
    rows[n+direction] |= 1 << (n+1-direction)
    return rows


def strong(rows):
    for j in range(len(rows)):
        seen = 1 << j
        for _ in rows:
            for i, r in enumerate(rows):
                if (seen >> i) & 1:
                    seen |= r
        if seen != (1 << len(rows))-1:
            return False
    return True


def counts(rows):
    n = len(rows)
    full = (1 << n)-1
    dp = [[0]*n for _ in range(full+1)]
    for i in range(n):
        dp[1 << i][i] = 1
    for mask in range(1, full+1):
        for i in range(n):
            w = dp[mask][i]
            if w:
                todo = rows[i] & ~mask
                while todo:
                    bit = todo & -todo
                    todo ^= bit
                    dp[mask | bit][bit.bit_length()-1] += w
    paths = [sum(x) for x in dp]
    paths[0] = 1
    two = []
    for mask in range(full+1):
        total, sub = 0, mask
        while True:
            total += paths[sub]*paths[mask ^ sub]
            if sub == 0:
                break
            sub = (sub-1) & mask
        two.append(total)
    three = sum(two[m]*paths[full ^ m] for m in range(full+1))
    return paths[-1], two[-1], three


def active(word):
    ones = [i for i, x in enumerate(word) if x]
    zeros = [i for i, x in enumerate(word) if not x]
    if len(ones)<2 or len(zeros)<2:
        return set()
    return set(range(ones[1]+1, zeros[-2]))


def one_bound(words):
    n = len(words[0])
    for a, b in (words, words[::-1]):
        if a[0] and not a[-1]:
            left = next((i for i in range(1,n-1) if b[i]), n)
            right = max((i for i in range(1,n-1) if not b[i]), default=-1)
            return 2**(n-2) if left >= right else 3**(right-left-1)*2**(n-3-right+left)
    a, b = words if words[0][0] else words[::-1]
    left = next((i for i in range(n) if b[i]), n)
    right = max((i for i in range(n) if not a[i]), default=-1)
    if left < right:
        return 3**(right-left-1)*2**(n-3-right+left)
    return 2**(n-2-(left == right))


def check():
    total = 0
    for n in range(1, 6):
        words = list(product((0,1), repeat=n))
        for u, v in product(words, repeat=2):
            aa, ab = active(u), active(v)
            b, a, c = len(aa & ab), len(aa ^ ab), n-len(aa | ab)
            for direction in range(2):
                t = board(u, v, direction)
                values = counts(t)
                total += 1
                for s, k in enumerate(values, 1):
                    assert k <= s*(s+1)*(s+2)**n
                    if s > 1:
                        assert (s+2)**4*k >= (s+2)**b*(s+1)**a*s**c
                if n >= 4 and strong(t):
                    assert values[0] >= one_bound((u,v))
    print("Word pairs with arrow", total)
    for d in (2,4,8,16):
        for w in range(d+1):
            got = [0]*d
            for subset in combinations(range(d), w):
                got[reduce(xor, subset, 0)] += 1
            correction = 0 if w % 2 else (-1)**(w//2)*comb(d//2, w//2)
            for x,v in enumerate(got):
                assert v*d == comb(d,w)+((d-1) if x == 0 else -1)*correction
    print("All subset XOR and weight tests pass through D=16")


if __name__ == "__main__":
    check()
