"""Exit rays, the low bit of a separating run, and actual winner origins."""
from collections import Counter
from itertools import product
from random import Random


def check(word):
    row = word
    n = len(row)
    # Unique source and chronological list of all paid child cells.
    paths = [(i, ()) for i in range(n)]
    tests = ties = assigned = pairs = 0
    peak = 0
    for t in range(1, n):
        prev, old = row, paths
        row = tuple(abs(a-b) for a, b in zip(prev, prev[1:]))
        paths = []
        for x, h in enumerate(row):
            if not h:
                paths.append(None)
                continue
            a, b = prev[x:x+2]
            origin, events = old[x+(a < b)]
            if min(a, b):
                events += ((t, x, min(a, b)),)
            paths.append((origin, events))
        last = None
        # Test all even, positive pairs with only odd entries in between.
        for i, h in enumerate(row):
            if h % 2:
                continue
            if h and last is not None and i > last+1:
                gap = i-last-1
                k = gap & -gap
                if k <= t:
                    tests += 1
                    masks = [any(time > t-k and payment % 2
                                 for time, pos, payment in paths[e][1])
                             for e in (last, i)]
                    assert any(masks)
                    ties += all(masks)
                else:
                    assert paths[last][0] != paths[i][0]
            last = i if h else None
        # Count entire {1,4} sections by common root and one payment.
        for val in (2, 4):
            rays = Counter()
            runs = Counter()
            families = {}
            last = None
            start = 0
            for i, h in enumerate(row):
                if h == 1:
                    continue
                if h != val:
                    last, start = None, i+1
                    continue
                origin, events = paths[i]
                if last is not None and paths[last][0] > origin:
                    raise AssertionError("unordered sources")
                if not (last is not None and paths[last][0] == origin and i == last+1):
                    runs[start, origin] += 1
                if len(events) == 1:
                    pairs += 1
                    H = word[origin]
                    a = b = origin
                    while a and word[a-1] % H == 0:
                        a -= 1
                    while b+1 < n and word[b+1] % H == 0:
                        b += 1
                    j, u, loss = events[0]
                    assert loss == H-val
                    assert (u == a-1) ^ (u+j == b+1)
                if events:
                    j, u, loss = events[-1]
                    if len(events) == 1:
                        t0, z = 0, origin
                    else:
                        t0, z, _ = events[-2]
                    # The left and right physical exits of the penultimate node.
                    assert u <= z <= u+j-t0
                    # Compute its core on demand, independently of earlier metadata.
                    hist = word
                    for _ in range(t0):
                        hist = tuple(abs(x-y) for x,y in zip(hist,hist[1:]))
                    c = e = z
                    H0 = hist[z]
                    while c and hist[c-1] % H0 == 0:
                        c -= 1
                    while e+1 < len(hist) and hist[e+1] % H0 == 0:
                        e += 1
                    assert H0 == val+loss
                    assert (u == c-1) ^ (u+j-t0 == e+1)
                    side = -1 if u == c-1 else 1
                    delta = c-1-i if side < 0 else i-(e+1-(t-t0))
                    assert 0 <= delta <= t-j
                    group = (start, t0, z, side)
                    families.setdefault(group, {})[sum(r == 1 for r in row[start:i])] = delta
                if (last is not None and last+1 < i and paths[last][0] == origin
                        and len(events) == len(paths[last][1]) == 1):
                    k = (i-last-1) & -(i-last-1)
                    assert k <= t
                    y = max((last, i), key=lambda e: paths[e][1][0][0])
                    j, u, loss = paths[y][1][0]
                    assert t-j < k and loss % 2
                    if u == a-1:
                        assert a-1-k < y <= a-1
                        key = ('L', k if y == i else 0)
                    else:
                        assert b+1-t <= y < b+1-t+k
                        key = ('R', k if y == last else 0)
                    rays[start, origin, key] += 1
                    assert rays[start, origin, key] == 1
                    assigned += 1
                last = i
            for (_, t0, _, side), by_run in families.items():
                distances = sorted(by_run.values())
                assert len(distances) <= (t-t0+1).bit_length()-1
                assert all(y >= 2*x+2 for x, y in zip(distances, distances[1:]))
            for (x, o), nr in runs.items():
                if word[o] == val+1:
                    peak = max(peak, nr)
                    assert nr <= 2*((t+1).bit_length()-1)
                    if min(word):
                        assert nr == 1
    return tests, ties, assigned, pairs, peak


if __name__ == "__main__":
    totals = [0]*4
    peak = cases = 0
    rng = Random(4095)
    def trial(word):
        global peak, cases
        counts = check(word)
        for i in range(4):
            totals[i] += counts[i]
        peak = max(peak, counts[-1])
        cases += 1
    for length in range(2, 8):
        for w in product(range(5), repeat=length):
            trial(w)
    for length in range(3, 9):
        for w in product((0, 1, 4, 5), repeat=length):
            trial(w)
    for _ in range(3000):
        trial(tuple(rng.randrange(0, 13) for _ in range(25)))
    trial((1, 0, 5, 1, 1))
    print("words, low-bit tests, both paid, ray charges, one-payment traces, peak runs")
    print(cases, *totals, peak)
