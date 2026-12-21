"""Eight-name Chan-Pak transitions. Requires nauty gentourng on PATH."""

from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

V = range(8)
EDGES = tuple(combinations(V, 2))
A = (238, 252, 248, 240, 33, 192, 144, 16)
B = (154, 252, 249, 240, 224, 193, 1, 64)
SIGMA = (0, 6, 7, 4, 5, 3, 1, 2)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def flip(T, edge):
    u, v = edge
    out = list(T)
    out[u] ^= 1 << v
    out[v] ^= 1 << u
    return tuple(out)


def opposite(T):
    return tuple(255 ^ (1 << i) ^ T[i] for i in V)


def move(T, p):
    out = [0]*8
    for i in V:
        out[p[i]] = sum(1 << p[j] for j in V if T[i] >> j & 1)
    return tuple(out)


def isos(T, U):
    left, right = [tuple(r.bit_count() for r in W) for W in (T, U)]
    for p in permutations(V):
        if all(left[i] == right[p[i]] for i in V) and move(T, p) == U:
            yield p


def height(T):
    n = len(T)
    dp = [[0]*n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for support in range(1, 1 << n):
        for i, count in enumerate(dp[support]):
            if count:
                extra = T[i] & ~support
                while extra:
                    bit = extra & -extra
                    dp[support | bit][bit.bit_length()-1] += count
                    extra -= bit
    return sum(dp[-1])


def profile(T):
    masks = []

    def extend(start, vertex, mask):
        if mask.bit_count() % 2 and T[vertex] >> start & 1:
            masks.append(mask)
        for j in range(start+1, 8):
            if not (mask >> j & 1) and T[vertex] >> j & 1:
                extend(start, j, mask | (1 << j))

    for v in V:
        extend(v, v, 1 << v)
    lengths = Counter(m.bit_count() for m in masks)
    pairs = sum(not (x & y) for x, y in combinations(masks, 2))
    regular = sum(all((T[i] & s).bit_count() == 2 for i in V if s >> i & 1)
                  for s in range(256) if s.bit_count() == 5)
    h = height(T)
    require(h == 1+2*len(masks)+4*pairs, T)
    return (h, lengths[3], lengths[5], lengths[7], pairs, regular)


def core_windows():
    # Every nontrivial choice of padding touching a changed edge, through
    # the maximum possible order of the target core.
    with TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / "cores")
        source = Path(__file__).with_name("chanpak_61_63_cores.cpp")
        run(["c++", "-std=c++17", "-O3", str(source), "-o", exe], check=True)
        for n, count in enumerate((6, 35, 353, 6008, 178133), start=5):
            words = check_output(["gentourng", "-cq", str(n)])
            require(len(words.splitlines()) == count, n)
            lines = check_output([exe, str(n)], input=words).splitlines()
            for line in lines:
                h, *T = map(int, line.split())
                require(height(T) == h, line)
                yield h, tuple(T)


def census():
    sources, internal, padded = Counter(), Counter(), Counter()
    for h, T in core_windows():
        n = len(T)
        sources[n, h] += 1
        if h == 63:
            require(n == 8 and sum(height(flip(T, e)) == 61 for e in EDGES) == 1, T)
            continue
        goals = {63: 8, 113: 9} if h == 61 else {127: 10}
        for size in range(n, max(goals.values())+1):
            for left in range(size-n+1):
                U = [(1 << size)-(2 << i) for i in range(size)]
                tail = (1 << size)-(1 << (left+n))
                for i, row in enumerate(T):
                    U[i+left] = (row << left) | tail
                for a, b in combinations(range(size), 2):
                    if size > n and left <= a and b < left+n:
                        continue
                    F = flip(U, (a, b))
                    target = height(F)
                    if target not in goals or size > goals[target]:
                        continue
                    if size > n or n != 8:
                        padded[n, size, h, target] += 1
                        print("extension", T, left, (a, b), profile(T), F)
                    else:
                        internal[profile(T), profile(F)] += 1
    print("source counts", sources)
    print("other sizes or changed core", padded)
    print("eight-name transitions")
    for key, count in sorted(internal.items()):
        print(count, key)
    require(padded == {(8, 9, 61, 113): 2}, padded)
    require(sources == {(7, 61): 1, (8, 61): 4, (8, 63): 2, (7, 113): 4,
                        (8, 113): 8, (9, 113): 2}, sources)
    totals = Counter()
    for (start, end), count in internal.items():
        totals[start[0], end[0]] += count
    require(totals == {(61, 63): 2, (61, 113): 4, (113, 127): 4}, totals)


def walks():
    T = A
    for e in [(3, 4), (2, 6)]*2:
        print("A", profile(T))
        T = flip(T, e)
    require(T == A, T)
    for T in (A, flip(A, (3, 4))):
        require(len(list(isos(T, T))) == 1 and not list(isos(T, opposite(T))), T)
    T, p = B, tuple(V)
    seen = set()
    for j in range(6):
        for a, b in ((1, 4), (4, 5), (0, 4), (1, 4)):
            if j == 0:
                print("B", profile(T))
                require(len(list(isos(T, T))) == 1 and not list(isos(T, opposite(T))), T)
            seen.add(T)
            T = flip(T, (p[a], p[b]))
        p = tuple(SIGMA[i] for i in p)
        require(T == move(B if j % 2 else opposite(B), p), j)
    require(T == B and len(seen) == 24, len(seen))


if __name__ == "__main__":
    walks()
    census()
