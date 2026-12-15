"""Two successive exits through 6,5,4 and the resulting common-source bound."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from random import Random


def C(t):
    return max(1, 2*((t+1).bit_length()-1))


def price(T, b=12):
    # An integer upper bound by reverse growth and greedy spacing.
    f, g = Fraction(1), Fraction(1)
    late = early = x = 0
    while f <= T:
        late += C(T//f)
        f, g = g, (f+g)*Fraction(b, b+1)
    while x <= T:
        early += 1
        x += x//b+2
    return late, early


def core(word, i):
    l = r = i
    while l and not word[l-1] % 6:
        l -= 1
    while r+1 < len(word) and not word[r+1] % 6:
        r += 1
    return l, r


def general(w, H, totals):
    # The two exterior entries flank a full core over {0,H,2H}.
    a = len(w)//2
    L = R = a
    while L and not w[L-1] % H:
        L -= 1
    while R+1 < len(w) and not w[R+1] % H:
        R += 1
    row = w
    path = [() if L <= i <= R and y == H else None for i, y in enumerate(w)]
    events = defaultdict(dict)
    for T in range(1, len(w)):
        new, hist = [], []
        for p, (x, y) in enumerate(zip(row, row[1:])):
            z = abs(x-y)
            prev = path[p+(x < y)]
            new.append(z)
            if z < 2 or prev is None or (len(prev) == 2 and min(x, y)):
                hist.append(None)
                continue
            if min(x, y):
                prev += ((T, p, z, p+(x < y)),)
            hist.append(prev)
            if len(prev) != 2 or z % 2:
                continue
            (j, v, h, _), (k, u, _, q) = prev
            left = v == L-1
            assert left ^ (v+j == R+1)
            w0 = w[L-1] if left else w[R+1]
            assert h in {w0 % H, (-w0) % H}
            if H % h == 0:
                l, r = L, R
                while l and not w[l-1] % h:
                    l -= 1
                while r+1 < len(w) and not w[r+1] % h:
                    r += 1
                assert (u == l-1) ^ (u+k == r+1)
                totals['divisor'] += 1
            else:
                m = v-q if left else q+k-1-(v+j)
                bucket = events[left, h]
                bucket[j] = max(bucket.get(j, 0), m)
                totals['nondivisor'] += 1
        row, path = new, hist
    for side in (False, True):
        hs = {h for turn, h in events if turn == side}
        assert len(hs) <= 2
        if len(hs) == 2:
            assert sum(hs) == H
            totals['complementary'] += 1
    for data in events.values():
        for i in data:
            for j in data:
                if j > i:
                    assert j-i >= min(data[i], data[j])+2
                    totals['paired'] += 1


def trace(w, totals):
    row = w
    path = [(i, ()) for i in range(len(w))]
    for T in range(1, len(w)):
        prev, hist = row, path
        row = tuple(abs(a-b) for a, b in zip(prev, prev[1:]))
        path = []
        groups = defaultdict(list)
        block = 0
        run = 0
        for i, h in enumerate(row):
            if h not in (1, 4):
                block = i+1
            if h == 4 and (i == 0 or row[i-1] != 4):
                run += 1
            if h < 4:
                path.append(None)
                continue
            a, b = prev[i:i+2]
            s, paid = hist[i+(a < b)]
            if min(a, b):
                paid += ((T, i, min(a, b), i+(a < b)),)
            path.append((s, paid))
            if h != 4 or w[s] != 6 or len(paid) != 2:
                continue
            (j, p, loss, _), (k, _, last, q) = paid
            assert loss == last == 1
            L, R = core(w, s)
            assert (p == L-1) ^ (p+j == R+1)
            left = p == L-1
            A, u = T-j, T-k
            m = p-q if left else q+k-1-(p+j)
            x = p-i if left else i+T-(p+j)
            assert 0 <= m <= x <= m+u+1 <= A
            groups[L, left].append((A, u, m, x, block, run))
            totals['paths'] += 1
        for points in groups.values():
            late = {}
            for A, u, m, x, block, run in points:
                if 12*u < A:
                    late[A] = (u, m)
                for B, v, n, y, segment, other in points:
                    if A < B:
                        assert n >= A+1-v and B-A >= min(m, n)+2
                        totals['different ages'] += 1
                        totals['sharp'] += B-A == min(m, n)+2
                        totals['same block separate runs'] += block == segment and run != other
                    if block == segment and run != other and x < y:
                        assert min(u, v) < y-x-1
                        totals['separations'] += 1
            ages = sorted(late)
            for a, b, c in zip(ages, ages[1:], ages[2:]):
                assert 13*c > 12*(a+b)
                totals['late triples'] += 1


if __name__ == "__main__":
    totals = Counter()
    for n in range(3, 10):
        for w in product((0, 1, 6), repeat=n):
            trace(w, totals)
            totals['words'] += 1
    rng = Random(84000000)
    for _ in range(4000):
        # Arbitrary exteriors, a divisible core and known choices of both flanks.
        k = rng.randrange(3, 17)
        w = [rng.randrange(10) for _ in range(4)] + [1]
        w += [rng.choice([0, 6, 6, 12]) for _ in range(k)] + [1]
        w += [rng.randrange(10) for _ in range(4)]
        trace(tuple(w), totals)
        totals['words'] += 1
    print(dict(totals))
    w = [2]+[1]*16+[6,0]*6+[0,6,6,6]
    test = Counter()
    trace(w, test)
    assert test['late triples'] == 1
    for _ in range(17):
        w = [abs(a-b) for a, b in zip(w, w[1:])]
    assert w == [4,4,2,2]+[0]*8+[4,0,4,4]
    print("three late groups, terminal row", w)
    totals = Counter()
    rng = Random(614)
    for H in range(6, 25):
        for _ in range(500):
            side = lambda: [rng.randrange(2*H) for _ in range(5)]+[rng.randrange(1, H)]
            w = side()+[rng.choice((0,H,H,2*H)) for _ in range(11)]+side()[::-1]
            general(w, H, totals)
    print("general-height cases", dict(totals))
    T = 84_000_000
    s, n = price(T)
    cap = 2*(s+n)+2*C(T)+1
    lower = (16384-(T+1)//16384-4+3)//4
    print(T, s, n, C(T), cap, lower)
    assert (s, n, cap, lower) == (1160, 191, 2807, 2814)
