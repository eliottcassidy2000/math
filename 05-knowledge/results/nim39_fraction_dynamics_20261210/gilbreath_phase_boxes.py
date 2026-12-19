"""Exact local identities behind GILBREATH-PHASE-BOXES.md."""
from math import comb


def lucas(k, x):
    return int((k & x) == k)


def runs(k):
    return (k & ~(k << 1)).bit_count()


def check(B, D):
    seen = wraps = 0
    for r in range(B):
        q = (r+D-1)//(2*D)
        m = q & (q-1)
        for a in range(D):
            k = (r+a) % B
            for b in range(D):
                for y in range(-2*B, 2*B):
                    # y is the translated right endpoint c-i.
                    if (y+b)//B != y//B:
                        continue
                    assert lucas(k, y+b) == (sum(
                        (comb(b, z) & 1) * lucas(k-z, y)
                        for z in range(min(k, b)+1)) & 1)
                    if r+a >= B:
                        assert k < D
                        wraps += 1
                    else:
                        for z in range(min(k, b)+1):
                            h = (k-z)//(2*D)
                            assert h in (q-1, q) and (h & m) == m
                            assert runs(h ^ m) <= 1
                            lo = lucas((k-z) % (2*D), y)
                            high = y//(2*D)
                            assert lucas(k-z, y) == (
                                lo & lucas(m, high) & lucas(h ^ m, high))
                    seen += 1
    return seen, wraps


def drift():
    # Every nonempty subset of dates in one circular interval.
    count = 0
    for B in (4, 8, 16):
        n = 3*B+2
        D = B//4
        for r in range(B):
            dates = [j for j in range(1,n+1) if (j-r) % B < D]
            for code in range(1, 1 << len(dates)):
                turns = [t for i,t in enumerate(dates) if code >> i & 1]
                # Start with either straight direction between consecutive turns.
                for parity in (0, 1):
                    v = [0]
                    for i, (a, b) in enumerate(zip(turns, turns[1:])):
                        v.append(v[-1] + (((i+parity) & 1) * (b-a)))
                    reduced = [(t-r) % B for t in turns]
                    variation = sum(abs(x-y) for x,y in zip(reduced, reduced[1:]))
                    assert max(min(x % B, -x % B) for x in v) <= variation
                    assert variation <= 2*D*(n//B+2)
                    count += 1
    return count


if __name__ == "__main__":
    cases = [check(B, D) for B in (4, 8, 16, 32, 64)
             for D in (1, 2, 4, 8) if 4*D <= B]
    print("factorizations", sum(t for t, _ in cases),
          "with wrapped order", sum(w for _, w in cases))
    print("turn words", drift())
