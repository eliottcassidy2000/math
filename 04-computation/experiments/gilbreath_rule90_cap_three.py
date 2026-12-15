"""Finite checks for gilbreath-rule90-cap-three-delays.md, standard library only."""
from collections import defaultdict
from itertools import product


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def step(row):
    return tuple(abs(a - b) for a, b in zip(row, row[1:]))


def wall(row):
    values = []
    while row:
        values.append(row[0])
        row = step(row)
    return values


def direct_age(x):
    """True integer strip with permanent zero right boundary. Detect cycles."""
    row = x + (3,)
    seen = set()
    t = 0
    while row not in seen:
        if row[0] > 1:
            return t - len(x)
        seen.add(row)
        row = step(row + (0,))
        t += 1
    return None


def parity(x, t):
    return sum(a for i, a in enumerate(x) if i & t == i) % 2


def last_mark(x):
    return max(i for i, a in enumerate(x) if a in (1, 2))


def programmed(x, a, span):
    """Force the next s+1 parity reads to zero by triangular inversion."""
    s = max(i for i, value in enumerate(wall(x)) if value)
    row = x
    for _ in range(s + 1):
        row += (a + span * (parity(row, len(row)) ^ (a % 2)),)
    return row


def finite_delays():
    prefixes = good = finite = infinite = lifts = 0
    for n in range(1, 9):
        q = 1 << n.bit_length()
        patterns = defaultdict(set)
        lookup = {}
        for age in range(q - 1):
            shift = q - 1 - age
            bits = tuple(int((n - i) & shift == n - i) for i in range(n))
            first = bits.index(1)
            x = (0,) * first + tuple(1 if b else 2 for b in bits[first:])
            check(bits not in lookup and max(wall(x)) <= 1 and direct_age(x) == age, x, age)
            lookup[bits] = age
            lifts += 1
        for x in product(range(4), repeat=n):
            prefixes += 1
            w = wall(x)
            if max(w) > 1:
                continue
            good += 1
            if not any(x):
                check(direct_age(x) == 0, x)
                continue
            j = last_mark(x)
            bits = tuple(a % 2 for a in x)
            p = [parity(x + (3,), t) for t in range(q)]
            predicted = next((t - n for t in range(n, n + q - 1)
                              if not any(p[u % q] for u in range(t - j, t + 1))), None)
            actual = direct_age(x)
            check(predicted == actual, x, actual, predicted)
            if actual is None:
                infinite += 1
            else:
                finite += 1
                patterns[j, actual].add(bits)
            if j == n - 1:
                check(actual == lookup.get(bits), x, actual)
            # A shortest arbitrary continuation, with the unused tail removed.
            r = n - 1 - max(i for i, v in enumerate(w) if v)
            forced = programmed(x, 0, 3)[:n + j + 1 - r]
            check(wall(forced)[-1] == 2 and max(wall(forced[:-1])) <= 1, x, forced)
        for (j, age), words in patterns.items():
            check(len(words) <= 1 << max(0, n - 2 - j), n, j, age)
    print('prefixes, good (including zero), nonzero finite, infinite, canonical lifts:',
          prefixes, good, finite, infinite, lifts)


def short_tails():
    tested = 0
    for n in range(1, 6):
        for x in product(range(4), repeat=n):
            if max(wall(x)) > 1:
                continue
            age = direct_age(x)
            for u in product(range(3), repeat=5):
                r = next((i for i, a in enumerate(u) if a), len(u))
                new = wall(x + (3,) + u)[n:]
                actual = next((i for i, a in enumerate(new) if a > 1), None)
                expected = age if age is not None and age <= r else None
                check(actual == expected, x, u, actual, expected)
                tested += 1
    print('ternary tails of length 5:', tested)


def shortest():
    # Independent unrestricted search of every continuation up to the predicted length.
    tested = 0
    for n in range(1, 6):
        for x in product(range(4), repeat=n):
            w = wall(x)
            if max(w) != 1:
                continue
            r = n - 1 - max(i for i, v in enumerate(w) if v)
            k = last_mark(x) + 1 - r
            hits = []
            for u in product(range(4), repeat=k):
                tested += 1
                new = wall(x + u)[n:]
                check(all(v <= 1 for v in new[:-1]), x, u)
                if new[-1] > 1:
                    hits.append(u)
            check(hits == [programmed(x, 0, 3)[n:n+k]], x, hits)
    print('bounded continuations checked through prefix length 5:', tested)


def arbitrary_heights():
    tested = 0
    for n in range(1, 7):
        for x in product(range(7), repeat=n):
            w = wall(x)
            if max(w) != 1:
                continue
            s = max(i for i, v in enumerate(w) if v)
            for a, span in ((0, 3), (1, 3), (2, 5), (15, 15)):
                if not s:
                    y = x + (a + span,)
                else:
                    y = programmed(x, a, span)
                    check(all(v % 2 == 0 for v in wall(y)[n:]), x, y)
                check(len(y) <= 2*n and max(wall(y)[n:]) >= 2, x, y)
                tested += 1
    print('uncapped theorem, bounded test instances:', tested)


if __name__ == '__main__':
    check(direct_age((1, 2)) == 1 and direct_age((1, 1, 2)) is None, 'delay controls')
    check(wall((1, 2, 3, 4, 1)) == [1, 1, 0, 0, 2], 'larger cap')
    finite_delays()
    short_tails()
    shortest()
    arbitrary_heights()
