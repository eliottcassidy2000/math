"""Exact local checks for the height-six prime-wall route. Standard library only."""
from itertools import accumulate, product
from math import isqrt

WHEEL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
WITNESS = (3, 6, 10, 2, 10, 2, 6, 10, 6, 6, 2, 6, 6, 6, 10,
           2, 10, 6, 6, 6, 2, 6, 6, 10, 6, 2, 6, 6, 10, 5)


def check(condition):
    if not condition:
        raise AssertionError("height-six arithmetic check failed")


def admissible(w):
    offsets = tuple(accumulate((2 * g for g in w), initial=0))
    check(len(offsets) <= WHEEL[-1])
    return all(len({t % p for t in offsets}) < p for p in WHEEL if p <= len(offsets))


def table(w):
    rows = [w]
    while len(w) > 1:
        w = tuple(abs(a - b) for a, b in zip(w, w[1:]))
        rows.append(w)
    return rows


def greedy(rows):
    j = 0
    path = [rows[-1][0]]
    for v in reversed(rows[:-1]):
        j += int(v[j] < v[j+1])
        path.append(v[j])
    return tuple(reversed(path))


def apex(w):
    return table(w)[-1][0]


def labels(w):
    offsets = tuple(accumulate((2 * g for g in w), initial=0))
    start = next(b for b in (1, 2) if all((b+x) % 3 for x in offsets))
    return tuple(int((start+x) % 3 == 1) for x in offsets)


def check_words():
    words = [()]
    sizes = []
    total = launches = 0
    while words:
        words = [w + (g,) for w in words for g in (2, 6, 10) if admissible(w + (g,))]
        sizes.append(len(words))
        for w in words:
            total += 1
            z = labels(w)
            check(all(g == 6 + 4*(b-a) for g, a, b in zip(w, z, z[1:])))
            if len(w) < 3:
                continue
            rows = table(w)
            check(max(rows[2]) <= 4)
            m = len(w)
            predicted = 4 * (sum(v for j, v in enumerate(z) if j & m == j) % 2)
            check(predicted == rows[-1][0])
            if m == 28 and greedy(rows) == (6,) + (4,)*27:
                launches += 1
    check(len(sizes) == 29 and sizes[-2:] == [352, 0] and launches > 0)
    check(admissible(WITNESS) and greedy(table(WITNESS)) == (6,) + (4,)*27 + (3, 2))
    print("words by length:", sizes)
    print("total, length-28 launches:", total, launches)


def check_exits():
    n = 0
    for length in range(2, 7):
        for w in product((2, 6, 10, 14, 18), repeat=length):
            if greedy(table(w)) != (6,) + (4,)*(length-1):
                continue
            for x in range(1, 42, 2):
                y = x + (1 if x % 4 == 1 else -1)
                n += 1
                check((apex(w[1:] + (x,)) == 1) == (apex(w[1:] + (y,)) == 0))
    print("unit transitions:", n)


def actual_primes(limit=1000000):
    flag = bytearray(b"\1") * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if flag[p]:
            flag[p*p::p] = b"\0" * ((limit-p*p)//p+1)
    primes = [p for p in range(3, limit+1) if flag[p]]
    good = []
    for i, (p, q) in enumerate(zip(primes, primes[1:])):
        g = (q-p)//2
        if g not in (2, 6, 10):
            continue
        w = (g,)
        j = i+1
        while j+1 < len(primes) and (primes[j+1]-primes[j])//2 in (2, 6, 10):
            w += ((primes[j+1]-primes[j])//2,)
            j += 1
            if greedy(table(w)) == (6,) + (4,)*(len(w)-1):
                good.append((len(w), p, w))
    print("actual positive controls, longest example:", len(good), max(good))


if __name__ == "__main__":
    check_words()
    check_exits()
    actual_primes()
