"""Run python3 -B check_inherit.py 9. Test the other two insertion maps."""
from itertools import product
import sys
from check_insert import padding, table
from diamond import coefficients, contains, data, valid


def insert_zero(w, gap, B):
    prefix = w[gap:][::-1]
    stack = []
    j = 0
    for c in prefix:
        if c == "1":
            if stack:
                stack.pop()
        else:
            if c == "0":
                stack.append(j)
            j += 1
    z = padding(w)[0]
    B = tuple(range(1, z+1)) + tuple(x+z for x in B)
    u = [x+1 for x in B]
    u.insert(j, 1)
    for i in sorted(range(j), key=B.__getitem__):
        p = B[i]
        t = j if i in stack else u.index(p)
        assert t >= j and u[i] > u[t]
        assert not any(u[t] < y < u[i] for y in u[i+1:t])
        u[i], u[t] = u[t], u[i]
    zz = padding(w[:gap]+"0"+w[gap:])[0]
    assert u[:zz] == list(range(1, zz+1))
    return tuple(x-zz for x in u[zz:])


def insert_one(w, gap, D):
    k = w[gap:].count("2")
    if k == w.count("2"):
        return D
    u = list(D)+[len(D)+1]
    for i in sorted(range(k), key=D.__getitem__, reverse=True):
        j = min((p for p in range(k, len(u)) if u[p] > u[i]), key=u.__getitem__)
        assert not any(u[i] < y < u[j] for y in u[i+1:j])
        u[i], u[j] = u[j], u[i]
    return tuple(u)


def run(n):
    tested = improved = 0
    for s in product("012", repeat=n-1):
        w = "0"+"".join(s)
        if not valid(w):
            continue
        old = table(w)
        for gap in range(1, n+1):
            zeros = table(w[:gap]+"0"+w[gap:])
            ones = table(w[:gap]+"1"+w[gap:])
            for (B, D), c in old.items():
                d = zeros[insert_zero(w, gap, B), D]
                e = ones[B, insert_one(w, gap, D)]
                assert d >= c and e >= c
                tested += 1
                improved += int(c < d)+int(c < e)
    print(n, tested, "lifts per letter, strict increases across both", improved, flush=True)


def minimal_merges(requests):
    if not requests:
        yield ""
        return
    for x in sorted({r[0] for r in requests}):
        new = tuple(r[1:] if x == r[0] else r for r in requests if r != x)
        for t in minimal_merges(new):
            yield x+t


def runs():
    # Demand (02)^5 with the initial zero used, and both required inversions.
    req = ("2"+"02"*4, "10", "21")
    small = {w for w in minimal_merges(req)
             if all(not all(contains(w[:i]+w[i+1:], r) for r in req)
                    for i in range(len(w)))}
    print("Five runs, minimal words and contained exceptions")
    for w in sorted(small):
        t = "0"+w
        assert valid(t)
        # Find an exceptional subsequence by successive deletions.
        while True:
            assert max(table(t).values()) > 1
            shorter = [t[:i]+t[i+1:] for i in range(1, len(t))]
            v = next((x for x in shorter if valid(x) and max(table(x).values()) > 1), None)
            if v is None:
                break
            t = v
        print("0"+w, t)
    w = "0202020210"
    C = table(w)
    assert max(C.values()) == 1
    print("Four runs", w, len(C), "terms all multiplicity-free")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    runs()
    for n in range(4, int(sys.argv[1])+1):
        run(n)

