"""Threshold and prime-wheel checks for the 7, 21, 63 ladder."""
from itertools import accumulate, product
from math import isqrt


def check(condition):
    if not condition:
        raise ArithmeticError("ladder check failed")


def route(g):
    a = [g]
    while len(a[-1]) > 1:
        r = a[-1]
        a.append(tuple(abs(x-y) for x, y in zip(r, r[1:])))
    h = a[-1][0]
    check(h > 0)
    i = 0
    tolls = []
    for r in reversed(a[:-1]):
        x, y = r[i:i+2]
        check(x != y)
        i += x < y
        tolls.append(min(x, y))
    check(g[i] == h+sum(tolls))
    return h, g[i], tuple(reversed(tolls))


def prime(n):
    return n > 1 and all(n % a for a in range(2, isqrt(n)+1))


def controls():
    for start, gaps, h, tolls in [
        (30427, (2, 9, 9), 7, (2, 0)), (27107, (1, 9, 8), 7, (1, 1)),
        (16759, (2, 12, 12), 10, (2, 0)), (93761, (1, 12, 11), 10, (1, 1)),
        (34613, (9, 9, 1, 8), 7, (1, 0, 1)),
        (552397, (2, 1, 33), 31, (1, 1)), (1949, (1, 11), 10, (1,))
    ]:
        vertices = list(accumulate((2*g for g in gaps), initial=start))
        check([x for x in range(start, vertices[-1]+1) if prime(x)] == vertices)
        check(route(gaps) == (h, max(gaps), tolls))


def wheel():
    # A word passes the mod-3 wheel when some initial residue avoids
    # zero all the way through its successive prime vertices.
    total = passed = count20 = count11 = 0
    for length in range(3, 6):
        for g in product(range(1, 13), repeat=length):
            total += 1
            if len({x % 3 for x in accumulate(g, initial=0)}) == 3:
                continue
            passed += 1
            r = g
            while len(r) > 1:
                r = tuple(abs(x-y) for x, y in zip(r, r[1:]))
            if r[0] not in (7, 10):
                continue
            h, source, bills = route(g)
            check(source >= h+2)
            if source > h+2:
                continue
            if bills[0] == 2:
                count20 += 1
                check(not any(bills[1:]) and all(x % h == 2 for x in g))
            else:
                count11 += 1
                t = 1+bills.index(1, 1)
                block = g
                for _ in range(t-1):
                    block = tuple(abs(x-y) for x, y in zip(block, block[1:]))
                check(all(x % h == 1 for x in block))
                check(any(x == h+1 and all(y % (h+1) == 1 for y in g[i:i+t])
                          for i, x in enumerate(block)))
    check(count20 and count11)
    print("words, wheel passes, equality (2,0), equality two unit payments", total, passed, count20, count11)


def ladder():
    previous = None
    for j in range(101):
        m = 7*3**j
        a = (m-1)//2
        check((a % 5 == 0) == (j % 4 == 1))
        check(((a+1) % 5 == 0) == (j % 4 == 3))
        check((m-1) % 12 not in (4, 10))
        for c in (6, 12):
            check((m-1-c)//12 == (m+1-c)//12)
        if not j:
            check((m+1) % 12 not in (4, 10))
            continue
        k, remainder = divmod(m+1, 12)
        check(remainder == (10 if j % 2 else 4))
        check(a == 6*k+(4 if j % 2 else 1))
        if previous is not None:
            check(k == 3*previous+(0 if j % 2 else 2))
        previous = k
    print("rungs 0 through 100 checked")


if __name__ == "__main__":
    controls()
    wheel()
    ladder()
