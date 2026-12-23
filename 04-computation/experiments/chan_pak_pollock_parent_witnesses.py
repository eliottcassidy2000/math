"""Exact Pollock-parent witnesses. Python 3.10+, standard library only."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product


def check(test, detail):
    if not test:
        raise ValueError(detail)


def bits(n):
    return bin(n)[2:] if n else ""


def val(w):
    return int(w or "0", 2)


def rc(w):
    return w[::-1].translate(str.maketrans("01", "10"))


def f(w):
    p = ans = 0
    for c in w:
        if c == "0":
            ans += p + (p & 1)
        p = p * 2 + int(c)
    return ans


def defect(w):
    return f(w) - val(w) + (val(w) & 1)


def pairs(w):
    ones = (i for i, c in enumerate(w) if c == "1")
    return -sum((1 << (j-i-1)) + (j == i+1) for i, j in combinations(ones, 2))


def const(x, y):
    return 1 + defect(bits(x)) + f(bits(y - 1))


def word(x, w, y):
    return bits(x) + w + rc(bits(y - 1))


def pollock(a):
    return 45 * a * (3*a + 1) // 2 - 1


def guards(a, main):
    if main:
        r = 3*a + 1
        return 96*r + 11, 160*r + 19 - r % 2
    return 192*a + 74, 320*a + 115


@lru_cache(None)
def splits(n, mask, tags):
    """All ordered two-path covers, classified by their apex-neighbor tags."""
    # For an ordinary pair i<j, mask bit one means j beats i.
    out = [0] * n
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        if mask >> k & 1:
            i, j = j, i
        out[i] |= 1 << j
    # dp[S][first,last] counts paths on S. -1 is empty.
    dp = [Counter() for _ in range(1 << n)]
    dp[0][-1, -1] = 1
    for s, table in enumerate(dp):
        for (i, j), count in table.items():
            for v in range(n):
                if s >> v & 1:
                    continue
                if j == -1 or out[j] >> v & 1:
                    dp[s | (1 << v)][v if i == -1 else i, v] += count

    def tag(v):
        return -1 if v == -1 else tags >> v & 1

    ans = Counter()
    for s, table in enumerate(dp):
        for (_, j), count in table.items():
            for (i, _), other in dp[-1-s].items():
                ans[tag(j), tag(i)] += count * other
    return ans


def paths(blocks):
    # An ordinary path on each side of the apex passes blocks in forward order.
    states = Counter({(-1, -1): 1})
    for block in blocks:
        nxt = Counter()
        for (a, b), count in states.items():
            for (i, j), weight in splits(*block).items():
                nxt[i if i != -1 else a, b if b != -1 else j] += count * weight
        states = nxt
    return sum(c for (a, b), c in states.items() if a != 1 and b != 0)


def chain(w):
    return [(1, 0, int(c)) for c in w]


def check_word(x, w, y):
    v = word(x, w, y)
    h = paths(chain(v))
    calc = (x*y*(1 << len(w)) + const(x, y) + y*val(w)
            - x*val(w[::-1]) + defect(w))
    check(h == 1 + f(v) == calc, (x, w, y, h, calc))
    return h


# Each tuple encodes n, x, y, lower mask/tags, upper mask/tags, deletion mask.
CASES = [
    (3, "0010010111", "000001000110", 2,
     (6, 7072, 602, 8, 36, 29, 52, 17),
     (7, 2316, 4930, 46, 74, 32802, 74, 9)),
    (10, "001101011101", "11010001100010", 2,
     (8, 271, 19566, 43748, 78, 4303588, 78, 20),
     (7, 3329, 217867, 8, 41, 1056769, 41, 33)),
    (31, "0111101", "111101011", 2,
     (7, 45207, 509, 8, 41, 1056769, 41, 33),
     (6, 17670, 9126, 1332, 40, 5460, 40, 10)),
    (94, "000010011000111", "11001100011100111", 0,
     (8, 40201343, 174, 17586, 35, 17586, 41, 10),
     (8, 1009, 92510924, 1560, 49, 1560, 37, 20)),
]


def check_pair(row, target):
    n, x, y, m, t, u, v, delete = row
    check(x > 0 and y > 0 and delete.bit_count() == 2, row)
    check(max(delete, t, v) < 1 << n and max(m, u) < 1 << (n*(n-1)//2), row)
    check((t ^ v) & ~delete == 0, row)
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        if (m ^ u) >> k & 1:
            check(delete & ((1 << i) | (1 << j)), row)
    for a, b, h in [(m, t, target), (u, v, target + 2)]:
        blocks = chain(bits(x)) + [(n, a, b)] + chain(rc(bits(y)))
        check(paths(blocks) == h, (row, h))


def finite():
    for a, w, wp, delta, row, rowp in CASES:
        def old(main, middle):
            x, y = guards(a, main)
            z = word(x, middle, y+1)
            g = paths(chain(z))
            check(g == 1 + f(z), (a, z))
            return g

        h = old(False, w) - pollock(a)
        hp = old(True, wp) - pollock(3*a+1)
        check(hp == 9*h + delta, a)
        check_pair(row, h)
        check_pair(rowp, 9*h)
        print("rung", a, "corrected", h, hp, "pairs at", h, 9*h)


U = bits(0x714EBEB1811145B3)
V = bits(0x6640D18D7479BBC7)
GENERIC = [(U, V), (V[::-1], U[::-1]), ("0", "0")]


def check_tokens(m, d, tokens, shifts):
    for (x, y), shift in zip(tokens, shifts, strict=True):
        check(len(x) == len(y) and (x[0], x[-1]) == (y[0], y[-1]), x)
        check(m*val(y) == d*val(x) and d*val(y[::-1]) == m*val(x[::-1]), x)
        check(defect(x) == pairs(x) and defect(y) == pairs(y), x)
        check(defect(x) - defect(y) == shift, x)


def verify_shift(m, d, x, y, tokens, shifts):
    xp, yp = d*x//m, m*y//d
    check((xp*m, yp*d) == (d*x, m*y), (x, y))
    base = const(x, y) - const(xp, yp)
    for ix in product(range(len(tokens)), repeat=2):
        w, z = ["0" + "".join(tokens[i][j] for i in ix) + "0" for j in (0, 1)]
        h = check_word(x, w, y)
        hp = check_word(xp, z, yp)
        check(h - hp == base + sum(shifts[i] for i in ix), (ix, x, y))
    return base


# Ordinary binary prefixes for both sides of each published transition.
# These guards have exact Pollock offset with multiplier 3/5 and zero carry cost.
SHORT = [
    (5329985, 8809920), (994665, 1658628),
    (4083945, 6790377), (391573945, 652480425),
    (394950740, 657711777), (2368728300, 3947764761),
    (2375299290, 3957817113), (14249863265, 23749390329),
]


def infinite():
    check(len(U) == len(V) == 63, "token width")
    check_tokens(41, 37, GENERIC, [2, -2, 0])
    short = [("0", "0")]
    for k in range(5):
        z = "1110" + "1"*k + "0001"
        short.append((z, z[::-1]))
    check_tokens(5, 3, short, [0]*len(short))
    for j, (x, y) in enumerate(SHORT):
        a, main = CASES[j//2][0], j % 2
        t = 3*a + 1 if main else a
        A, B = guards(a, main)
        check(bits(x).startswith(bits(A)) and bits(y-1).startswith(bits(B)), j)
        check(verify_shift(5, 3, x, y, short, [0]*len(short)) == pollock(t), j)
        p, q = (64*A + 40)//41*41, (64*B//37 + 1)*37
        check(64*A <= p < 64*(A+1) and 64*B < q <= 64*(B+1), j)
        base = verify_shift(41, 37, p, q, GENERIC, [2, -2, 0])
        check((pollock(t) - base) % 2 == 0, (t, base))
    # Hostile controls. The zero boundaries in the bridge formula matter.
    check(1+f(word(1, "1", 3)) != 6+const(1, 3)+3-1+defect("1"), "missing boundary")
    check(defect(U)-defect(V) != 0, "product alone misses the correction")
    print("63-bit sign pair, eight 3:5 prefix pairs and controls passed")


# Each pair gives +2. Reversed, exchanged words give -2 at the same ratio.
COVER = [
    (41, 37, val(U), val(V)),
    (125, 103, 0x72977DAD7B75C71B3D, 0x5E6C71CC63AEDF74A7),
    (209, 139, 0x341BABD2DDE951, 0x22A7D6B71CC60B),
    (181, 173, 0x126945C600F0477, 0x1198F37C30FC49F),
    (349, 207, 0x3665A1275201, 0x20439D33321B),
    (229, 185, 0x7ED2497713, 0x6674391D1F),
]


def cover():
    from fractions import Fraction as Q
    cells = range(128, 256)
    covered = set()
    for m, d, a, b in COVER:
        for p, q, u, v in [(m, d, bits(a), bits(b)), (d, m, bits(a)[::-1], bits(b)[::-1])]:
            check_tokens(p, q, [(u, v), (v[::-1], u[::-1])], [2, -2])

            @lru_cache(None)
            def good(r, prefix):
                lo = Q(val(prefix), 1 << len(prefix)) + Q(1, 10**6)
                hi = Q(val(prefix)+1, 1 << len(prefix)) - Q(1, 10**6)
                scales = [r/512, r/256, r/128]
                return [i for i in cells if any(lo < t*i and t*(i+1) < hi for t in scales)]

            for l, r in [("100", "1010"), ("100", "11"), ("1011", "11")]:
                for left, right in [(l, r), (r, l)]:
                    covered.update(product(good(Q(q, p), left), good(Q(p, q), right)))
    check(covered == set(product(cells, repeat=2)), len(covered))
    print("six ratios in both directions cover all", len(covered), "closed cells")


if __name__ == "__main__":
    finite()
    infinite()
    cover()
