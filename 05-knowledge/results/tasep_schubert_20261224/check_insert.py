"""Deterministic 2-insertion from INSERT.md. Run python3 -B check_insert.py 8."""
from collections import Counter
from functools import lru_cache
from itertools import product
import sys
from diamond import coefficients, valid


def padding(word):
    return (word[word.rindex("2")+1:].count("0"),
            word[:word.index("2")].count("1"))


def inserted_pair(word, gap, B, D):
    """gap counts letters before the new mark in the original word."""
    w = word[::-1]
    new = word[:gap]+"2"+word[gap:]
    z, f = padding(word)
    zz, ff = padding(new)
    r, ones = w.count("2"), w.count("1")
    b, m = r+ones, len(w)-r
    marks = [p for p, ch in enumerate(w) if ch == "2"]
    A = [p-i for i, p in enumerate(marks)]
    a = sum(x != "2" for x in word[gap:])
    s = sum(y <= a for y in A)
    rho = min([m, a+b-s] + [y+b-i for i, y in enumerate(A, 1) if y > a])
    assert rho >= ones

    # Merge the marked ranks among zero values. Ones are the initial interval.
    B = tuple(range(1, z+1))+tuple(y+z for y in B)
    old = w.replace("1", "")
    R = [y-i for i, y in enumerate((x for x, c in zip(B, old) if c == "2"), 1)]
    ranks = sorted(R+[rho-ones])
    marked = [y+i for i, y in enumerate(ranks, 1)]
    pool = sorted(set(range(1, len(B)+2))-set(marked))
    zeros = [x for x, c in zip(B, old) if c == "0"]
    relabel = dict(zip(sorted(zeros), pool))
    it, jt = iter(marked), iter(map(relabel.get, zeros))
    S = tuple(next(it) if c == "2" else next(jt)
              for c in new[::-1] if c != "1")
    assert S[:zz] == tuple(range(1, zz+1))
    B1 = tuple(y-zz for y in S[zz:])

    # Match inactive slots with right marks until the interface is reached.
    surviving = list(range(s, r))
    for q in range(m, a, -1):
        i = next((i for i in surviving if A[i] >= q), None)
        if i is not None:
            surviving.remove(i)
    n = min(a+b, m+s+len(surviving))
    assert n == rho+s+len(surviving)
    inds = surviving+list(range(n-a, b))

    # All positions in inds are now expressed at the final, zero-free level.
    D = (tuple(x+f for x in D[:r])+tuple(range(1, f+1))
         +tuple(x+f for x in D[r:]))
    T = list(D)
    T.insert(s, 0)
    for j, y in zip([s]+[i+1 for i in inds], [D[i] for i in inds]+[b+1]):
        T[j] = y
    assert T[r+1:r+1+ff] == list(range(1, ff+1))
    D1 = tuple(y-ff for y in T[:r+1]+T[r+1+ff:])
    return B1, D1


@lru_cache(2048)
def table(word):
    return dict(coefficients(word))


def check(limit):
    if not __debug__:
        raise RuntimeError("Run without -O for the assertions")
    for n in range(4, limit+1):
        counts = Counter()
        for suffix in product("012", repeat=n-1):
            word = "0"+"".join(suffix)
            if not valid(word):
                continue
            source = table(word)
            for gap in range(1, n+1):
                target = table(word[:gap]+"2"+word[gap:])
                seen = set()
                for pair, c in source.items():
                    lifted = inserted_pair(word, gap, *pair)
                    assert lifted not in seen
                    seen.add(lifted)
                    d = target.get(lifted, 0)
                    assert d >= c, (word, gap, pair, c, lifted, d)
                    counts[c, d] += 1
        print(n, "lifted coefficients", sum(counts.values()),
              "old,new multiplicities", dict(sorted(counts.items())), flush=True)


if __name__ == "__main__":
    check(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
