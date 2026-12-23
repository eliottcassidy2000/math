"""An exact two-apex difference with a seven-site block between two chains."""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product

from chan_pak_four_letter_quotients import change
from chan_pak_two_apex_prefix_transport import stats


CORE = 157695
# Columns indexed by d mod 18 divided by two
MASKS = (49, 21, 41, 13, 37, 73, 97, 69, 25)
OFFSETS = (0, 2, 4, 6, 8, 10, 12, 14, -2)
THREE = stats(7, CORE)


def check(ok):
    if not ok:
        raise ArithmeticError("two-apex central block check failed")


def edge(i, j):
    if i < 2 or j < 2:
        return i > j
    return (j-i) % 5 in (1, 2)


def two_paths():
    h = 0
    starts, ends, pairs = Counter(), Counter(), Counter()
    for seq in permutations(range(7)):
        cuts = [i for i in range(1, 7) if not edge(seq[i-1], seq[i])]
        if not cuts:
            h += 1
            starts[seq[0]] += 1
            ends[seq[-1]] += 1
        if len(cuts) <= 1:
            for j in cuts or range(1, 7):
                pairs[seq[j-1], seq[j]] += 1
    check(h == 15 and 2*h+sum(pairs.values()) == 480)
    check(starts == Counter({i: 3 for i in range(2, 7)}) and ends == {0: 15})
    for a in MASKS:
        left = sum(t for (i, j), t in pairs.items() if not (a >> i & 1))
        right = sum(t for (i, j), t in pairs.items() if a >> j & 1)
        check(left == 183 and right+6 == 183)

    def crossing(a, b):
        return sum(t for (i, j), t in pairs.items() if not (a >> i & 1) and b >> j & 1)

    for b, g in zip(MASKS, OFFSETS):
        check(crossing(13, b)-crossing(b, 13)+6 == g)
    print("core", h, 2*h+sum(pairs.values()), "offsets", OFFSETS)


@lru_cache(None)
def block(a, b, m, h, p):
    # Independent subset path covers of the full seven-site block in three gaps.
    out = Counter()
    for (i, u, j, v), weight in THREE:
        if u >= 0 and h == 2 and not (a >> u & 1):
            continue
        if v >= 0 and not p and not (b >> v & 1):
            continue
        out[m if i < 0 else (a >> i & 1),
            h if j < 0 else (b >> j & 1), int(p or v >= 0)] += weight
    return out


def chain(z, w, flip):
    for d in w:
        x, y = divmod(d, 2)
        if flip:
            x, y = y, x
        new = Counter()
        for (m, h, p), c in z.items():
            new[x, h, p] += c
            if h != 2 or x:
                new[m, y, p] += c
            if p or y:
                new[m, h, 1] += c
        z = new
    return z


def value(P, Q, b, reverse):
    ans = 0
    for flip in (False, True):
        z = chain({(0, 2, 0): 1}, P, flip)
        a1, b1 = (b, 13) if flip else (13, b)
        nxt = Counter()
        for state, c in z.items():
            for residual, m in block(a1, b1, *state).items():
                nxt[residual] += m*c
        z = chain(nxt, [3-d for d in Q[::-1]], flip)
        ans += sum(c for (m, h, p), c in z.items()
                   if not m and (h == 0 or h == 2 and flip == reverse))
    return ans


def pair(P, Q, b):
    return value(P, Q, b, False), value(P, Q, b, True)


def direct(P, Q, b, reverse):
    tags = [*P, *(2*((13 >> i) & 1)+((b >> i) & 1) for i in range(7)),
            *(3-d for d in Q[::-1])]
    n = len(tags)+2
    out = [0]*n
    for i in range(n):
        for j in range(i+1, n):
            if j == 1:
                f = not reverse
            elif i < 2:
                f = tags[j-2] >> (1-i) & 1
            elif len(P)+2 <= i < j < len(P)+9:
                f = edge(i-len(P)-2, j-len(P)-2)
            else:
                f = True
            u, v = (i, j) if f else (j, i)
            out[u] |= 1 << v

    @lru_cache(None)
    def finish(i, todo):
        if todo == 0:
            return 1
        return sum(finish(j, todo ^ (1 << j)) for j in range(n)
                   if out[i] & todo & (1 << j))

    return sum(finish(i, ((1 << n)-1) ^ (1 << i)) for i in range(n))


def xy(w):
    x = y = 0
    for d in w:
        x, y = 2*x+(d >> 1), 2*y+(d & 1)
    return x, y


def address(x, y):
    return tuple(2*((x >> i) & 1)+((y >> i) & 1)
                 for i in reversed(range(max(x.bit_length(), y.bit_length()))))


def reading(w):
    return change(w) - (w[-1] & 1) + (w[-1] >> 1)


def formula(P, Q, b):
    x, y = xy(P)
    p, q = xy(Q)
    d0 = OFFSETS[MASKS.index(b)]-6
    return (d0 + 6*((P[-1] & 1)-(P[-1] >> 1))
            + 480*(y*p-x*q) + 15*(reading(P)-reading(Q))
            + 183*(y-x+p-q))


def prescribe(E):
    check(E % 2 == 0)
    i = E % 18 // 2
    t = (E-OFFSETS[i])//18
    x = (-t*pow(149, -1, 44)) % 44
    y = (t+149*x)//44
    if y <= 2*x:
        j = 1+(2*x-y)//61
        x, y = x+44*j, y+149*j
    check(44*y-149*x == t and y > 2*x)
    w = address(x, y)
    return w, MASKS[i]


def main():
    check(sum((not edge(i, j)) << k
              for k, (i, j) in enumerate((i, j) for i in range(7)
                                          for j in range(i+1, 7))) == CORE)
    two_paths()
    for d, e in product(range(4), repeat=2):
        P, Q = (d,), (e,)
        for b in MASKS:
            h, k = pair(P, Q, b)
            check(h-k == formula(P, Q, b))
        for flip in (False, True):
            check(value(P, Q, 21, flip) == direct(P, Q, 21, flip))
    for n in range(4):
        for w in product(range(4), repeat=n):
            for b, g in zip(MASKS, OFFSETS):
                P = (3, 3)+w+(1,)
                h, k = pair(P, P, b)
                check(h-k == g)
    for E in range(-180, 182, 2):
        w, b = prescribe(E)
        P, Q = w+(0, 0, 1), w+(0, 1)
        h, k = pair(P, Q, b)
        check(h-k == E == formula(P, Q, b))
    a = 3
    for i in range(18):
        E = 45*a*(3*a+1)//2-1
        w, b = prescribe(E)
        P, Q = w+(0, 0, 1), w+(0, 1)
        h, k = pair(P, Q, b)
        check(h-k == E == formula(P, Q, b) and b == 37)
        if i < 4:
            print(a, ''.join(map(str, w)), h, k, E)
        a = 3*a+1
    for n in range(2, 7):
        w = (3,)*(n-1)+(1,)
        check(reading(w) == 2**(n-1)-1)
        for m in range(1, n):
            for z in product(range(4), repeat=m):
                check(formula(w, z, 21) != 2)
    print("direct, mirror, even difference and short right wing checks passed")


if __name__ == '__main__':
    main()
