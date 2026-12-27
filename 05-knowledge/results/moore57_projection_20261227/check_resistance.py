"""Check RESISTANCE.md by path DP, marked words and exact integer arithmetic."""
from itertools import combinations, permutations


def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def hq(t):
    size = 1 << len(t)
    dp = [[0]*len(t) for _ in range(size)]
    h = [1]
    for s in range(1, size):
        for i in vertices(s):
            r = s ^ (1 << i)
            dp[s][i] = sum(dp[r][j] for j in vertices(t[i] & r)) if r else 1
        h.append(sum(dp[s]))
    return h[-1], sum(a*b for a, b in zip(h, reversed(h)))


def insert(t, b):
    return [r + ((1-(b >> i & 1)) << len(t)) for i, r in enumerate(t)] + [b]


def fromword(w):
    t = [0]*9
    for bit, (i, j) in zip(w, combinations(range(9), 2), strict=True):
        if bit == '1':
            t[i] |= 1 << j
        else:
            t[j] |= 1 << i
    return t


# Old labels 0=port, 1..5=exterior. Expanded labels 0..4=exterior, 5..=chain.
CORE = (54, 12, 24, 49, 34, 6)


def expand(m):
    a = [(r >> 1) + ((2**m-1) << 5)*(r & 1) for r in CORE[1:]]
    return a + [27 + 2**(5+m)-2**(6+j) for j in range(m)]


def coefficients():
    # Count external words with q nonadjacent port occurrences and one unconstrained
    # head z between the specified exterior vertex and the marked occurrence.
    result = []
    for q in (1, 2, 3):
        a, b = [0]*5, [0]*5
        for v in permutations(range(1, 7)):
            for occ in combinations(range(7), q):
                w = []
                for j in range(7):
                    if j in occ:
                        w.append(0)
                    if j < 6:
                        w.append(v[j])
                k = w.index(6)
                if k == 0 or k == len(w)-1 or ((w[k-1] == 0) == (w[k+1] == 0)):
                    continue
                if all(6 in (i, j) or CORE[i] >> j & 1 for i, j in zip(w, w[1:])):
                    if w[k-1] == 0:
                        b[w[k+1]-1] += 1
                    else:
                        a[w[k-1]-1] += 1
        result.extend([a, b])
    check(result == [[15,15,21,17,19], [5,7,3,9,9], [34,31,16,37,41],
                     [5,6,5,10,8], [14,14,0,18,20], [0,0,0,0,0]])
    print("Coefficients of twice the symmetric interaction:")
    for row in result:
        print(row)


def test_homogeneous():
    counts = []
    for m in (1, 2):
        a = expand(m)
        h = hq(a)[0]
        check(h == 16*2**m+1)
        counts.append([(hq(insert(a, e))[0]-h)//2 for e in range(32)])
    print("mask, coefficient of Q in twice cut, coefficient of h in twice cut")
    for e, (p, q) in enumerate(zip(*counts)):
        a, b = q-p, 4*p-2*q
        if e in (0, 1, 2, 27, 31):
            check((a, b) == {0:(0,0), 1:(16,2), 2:(15,4),
                             27:(16,0), 31:(21,-18)}[e])
        else:
            check(a >= 16 and 4*(a-16)+b >= 8)
        print(e, a, b)
    for left in (1, 2):
        for right in (1, 2):
            m = left+right
            mask = 31 + ((2**right-1) << (5+left))
            check(hq(insert(expand(m), mask))[0] ==
                  32*2**m+1+5*2**left-16*2**right)


def small():
    for m in (1, 2, 3):
        a = expand(m)
        h = hq(a)[0]
        answers = []
        for b in range(1 << len(a)):
            y = hq(insert(a, b))[0]
            if abs(y-2*h) == 1:
                answers.append((b & 31, b >> 5, y-2*h))
        print("width", m, "external mask, chain mask, sign:", answers)
        expect = [(1, 0, 1)]+[(27, (2**j-1) << (m-j), -1) for j in range(m+1)]
        if m == 1:
            expect.append((2, 0, 1))
        if m == 2:
            expect.extend([(2, 0, -1), (31, 0, 1)])
        check(sorted(answers) == sorted(expect))


def farey():
    for w, sign in [('110111101110111111111111011111111111', 1),
                    ('101010101111111110001111111101111110', -1)]:
        h, q = hq(fromword(w))
        check(319*h-16*q == sign)
        parent = h+1024*q
        print("Y profile", h, q, "parent", parent, "child", 2*parent+sign)


if __name__ == '__main__':
    coefficients()
    test_homogeneous()
    small()
    farey()
