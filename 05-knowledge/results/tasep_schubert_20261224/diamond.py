"""Positive graph for Defant 6.2. Run python3 -B diamond.py 01002112.
Use --census N for all two-descent states through N and small signed controls.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
import sys


def valid(word):
    return (set(word) == set("012") and word.startswith("0")
            and word.index("1") < word.rindex("0")
            and word.index("2") < word.rindex("1"))


def permutation(word):
    counts = [0, word.count("0"), len(word) - word.count("2")]
    result = []
    for ch in word:
        counts[int(ch)] += 1
        result.append(counts[int(ch)])
    return tuple(result)


def data(word):
    """Ignore forced initial fixed slots of the reversed word."""
    if not valid(word):
        raise ValueError("Expected a word starting 0 with both 10 and 21 as subsequences")
    r = word.count("2")
    b = r + word[word.index("2"):].count("1")
    k = 0
    stack, smaller, steps = [], [], []
    for ch in reversed(word):
        if ch == "2":
            smaller.append((1 << len(smaller)) - 1)
            k += 1
        elif ch == "0" and k:
            smaller.append(sum(1 << i for i in stack))
            stack.append(len(smaller)-1)
            steps.append(-k)
        elif ch == "1":
            if stack:
                stack.pop()
            if 0 < k < r:
                steps.append(k)
    return r, b, tuple(smaller), tuple(steps)


def starts(smaller, r):
    """Assign ranks in a linear extension. Skip values needing >r right moves."""
    a = [0] * len(smaller)

    def visit(mask, rank):
        if not mask:
            yield tuple(a)
        left = mask
        while left:
            bit = left & -left
            i = bit.bit_length()-1
            if not smaller[i] & mask:
                a[i] = rank
                yield from visit(mask ^ bit, rank+1)
            left ^= bit
            if (mask ^ left).bit_count() > r:
                break
    yield from visit((1 << len(a))-1, 1)


def trim(w):
    while w and w[-1] == len(w):
        w = w[:-1]
    return w


def pad(w, n):
    return w + tuple(range(len(w)+1, n+1))


@lru_cache(maxsize=200000)
def cut(w, k):
    """Bergeron-Sottile (4.2.1), larger exchanged values strictly decreasing."""
    w = pad(w, max(len(w), k)+1)
    out = set()

    def choose(u, remaining, ceiling):
        if not remaining:
            out.add(trim(u))
            return
        floor = max(u[i] for i in remaining)
        for j in range(k, len(u)):
            y = u[j]
            if not floor < y < ceiling:
                continue
            for i in remaining:
                x = u[i]
                if not any(x < z < y for z in u[i+1:j]):
                    v = u[:i]+(y,)+u[i+1:j]+(x,)+u[j+1:]
                    choose(v, remaining-{i}, y)
    choose(w, set(range(k)), len(w)+1)
    return tuple(sorted(out))


@lru_cache(maxsize=300000)
def edges(w, step):
    if step > 0:
        return cut(w, step)
    k = -step
    if 1 not in pad(w, k+1)[:k+1]:
        return ()
    return tuple(trim(tuple(x-1 for x in v if x != 1))
                 for v in cut(w, k) if len(v) > k and v[k] == 1)


def coefficients(word):
    """Map each allowed pair with a path to its exact number of paths."""
    r, b, smaller, steps = data(word)
    for B in starts(smaller, r):
        counts = {trim(B): 1}
        for step in steps:
            updated = {}
            for u, c in counts.items():
                for v in edges(u, step):
                    updated[v] = updated.get(v, 0)+c
            counts = updated
            if not counts:
                break
        for D, c in counts.items():
            if len(D) <= b:
                assert tuple(sorted(D[r:])) == D[r:]
                yield (B, pad(D, b)), c


def paths(word, B, D):
    steps = data(word)[3]

    def visit(track):
        i = len(track)-1
        if i == len(steps):
            if track[-1] == trim(D):
                yield track
            return
        for v in edges(track[-1], steps[i]):
            yield from visit(track + (v,))
    return visit((trim(B),))


def contains(word, pattern):
    it = iter(word)
    return all(c in it for c in pattern)


def two_returns(word):
    p, q, tail = word.split("2")
    return (contains(p, "0100") and (q+tail).count("1") >= 2
            and (len(q) >= 2 or contains(p, "0100100")))


def witness(word):
    print("word", word, "w", permutation(word), "steps", data(word)[3])
    for (B, D), c in coefficients(word):
        if c > 1:
            print("B", B, "D", D, "multiplicity", c)
            tracks = paths(word, B, D)
            for _ in range(2):
                print("  ", " -> ".join("".join(map(str, pad(u, max(len(B), len(D)))))
                                        for u in next(tracks)))
            return
    print("multiplicity-free")



def signed(word):
    """Independent signed table and original rotation filter, from two.py."""
    from two import decode, flags, lift, state, transfers
    n = len(word)
    r = word.count("2")
    o = word.count("1")
    H = tuple(r+word[i+1:].count("1") for i in reversed(range(n)) if word[i] == "2")
    H += tuple(r+o+word[i+1:].count("0") for i in reversed(range(n)) if word[i] != "0")
    assert state(n, H) == permutation(word)
    _, p = flags(H)
    b, h = H[r-1], H[H[0]]
    U = decode([H[i]-i-1 for i in range(r)], b)
    slots = tuple(p[i+H[i]]-h for i in range(r))
    for (A, B), c in transfers(U, n+r-h, slots, r).items():
        if lift(n, H, A, B):
            D = tuple(b+1-x for x in A[:r]+A[r:][::-1])
            yield (B, D), c


def census(N):
    if not __debug__:
        raise RuntimeError("Use Python without -O for exact comparisons")
    prev = set()
    for n in range(4, N+1):
        bad, small = set(), set()
        hist = Counter()
        nr = br = cross = terms = 0
        for suffix in product("012", repeat=n-1):
            word = "0"+"".join(suffix)
            if not valid(word):
                continue
            C = dict(coefficients(word))
            if n <= 8:
                S = dict(signed(word))
                assert C == S, (word, list(C.items())[:4], list(S.items())[:4])
                cross += 1
                terms += len(C)
            top = max(C.values())
            hist[top] += 1
            if word.count("2") == 2:
                nr += 1
                br += top > 1
                assert two_returns(word) == (top > 1), word
            inherited = any(word[:j]+word[j+1:] in prev for j in range(1, n))
            assert not inherited or top > 1, word
            if top > 1:
                bad.add(word)
                if not inherited:
                    small.add(word)
        print("n", n, "states", sum(hist.values()), "maxima", dict(sorted(hist.items())),
              "bad", len(bad), "minimal", len(small), "r2", br, "/", nr, flush=True)
        if cross:
            print("  signed comparison", cross, "states", terms, "nonzero terms")
        print("  minimal words", *sorted(small), flush=True)
        prev = bad
        if n == 8:
            for word in sorted(bad):
                witness(word)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--census"]:
        census(int(sys.argv[2]))
    else:
        for arg in sys.argv[1:] or ["01002112"]:
            witness(arg)

