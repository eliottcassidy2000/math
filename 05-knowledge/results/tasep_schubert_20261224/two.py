"""Exact two-inverse-descent test. Run python3 two.py [maximum n, default 10]."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb
import sys


def check(test):
    if not test:
        raise ArithmeticError("failed control")


def code(w):
    return tuple(sum(x > y for y in w[i+1:]) for i, x in enumerate(w))


def decode(c, n):
    pool = list(range(1, n+1))
    return tuple([pool.pop(x) for x in c] + pool)


def state(n, H):
    w = list(range(1, n+1))
    for h in H:
        w.insert(n-h, w.pop())
    return tuple(w)


def all_two(n):
    """One move word per rotation class, by Defant §3.1."""
    for counts in product(*(range(h) for h in range(2, n))):
        H = tuple(h for h, count in enumerate(counts, 2) for _ in range(count))
        if H and H[0] < len(H) <= H[0] + H[H[0]]:
            yield H


def flags(H):
    returns = [i+h for i, h in enumerate(H, 1)]
    lam = tuple(sum(t <= j for t in returns) for j in range(1, len(H)+1))
    return lam, tuple(h+l for h, l in zip(H, lam))


@lru_cache(None)
def lower(A, i, r):
    """Adjoint to y_i by Monk. Positions are zero based only in Python."""
    terms = []
    for j in range(len(A)):
        s, t = sorted((i, j))
        if A[s] <= A[t] or any(A[s] > x > A[t] for x in A[s+1:t]):
            continue
        W = list(A)
        W[s], W[t] = W[t], W[s]
        if W[r:] == sorted(W[r:]):
            terms.append((tuple(W), 1 if i == s else -1))
    return terms


@lru_cache(maxsize=128)
def transfers(U, K, slots, r):
    """Compute all signed coefficients, retaining exact cancellation."""
    if not slots:
        return {(U, tuple(range(1, K+1))): 1}
    i = len(slots)-1
    terms = transfers(U, K, slots[:-1], r).copy()
    for j in range(K-1, slots[i]-1, -1):
        for (A, B), weight in list(terms.items()):
            if B[j-1] > B[j]:
                continue
            D = B[:j-1] + (B[j], B[j-1]) + B[j+1:]
            for W, sign in lower(A, i, r):
                key = W, D
                terms[key] = terms.get(key, 0) + weight * sign
        terms = {key: value for key, value in terms.items() if value}
    return terms


def lift(n, H, A, B):
    lam, p = flags(H)
    r, h = lam[-1], H[H[0]]
    W = list(A) + list(range(len(A)+1, h+1)) + [h+x for x in B]
    for i in range(r, len(H)):
        x = W.pop(p[i]-1)
        if any(y > x for y in W[i:p[i]-1]):
            return None
        if lam[i] > lam[i-1] and any(y > x for y in W[:i]):
            return None
        W.insert(i, x)
    if W[len(H):] != sorted(W[len(H):]):
        return None
    C = decode([n-j+l for j, l in enumerate(lam, 1)], n+r)
    return tuple(W[C.index(i)] for i in range(1, n+r+1))


def expansion(n, H):
    """Yield (sigma, q degree, coefficient). H must have two moves of n."""
    lam, p = flags(H)
    r, h = lam[-1], H[H[0]]
    check(1 <= r <= H[0])
    U = decode([H[i]-i-1 for i in range(r)], H[r-1])
    slots = tuple(p[i+H[i]]-h for i in range(r))
    for (A, B), v in transfers(U, n+r-h, slots, r).items():
        sig = lift(n, H, A, B)
        if sig:
            check(v > 0)
            yield sig, sum(code(B)), v


def controls():
    check({s: (d, c) for s, d, c in expansion(5, (2, 3, 4, 4))} ==
          {(1, 6, 4, 3, 2, 5): (0, 1), (2, 5, 4, 3, 1, 6): (1, 1)})
    for k in range(2, 6):
        for a in range(2, k+2):
            H = (a, k+2) + (2*k+1,)*(k+2) + tuple(range(2*k+3, 4*k, 2))
            A = (1, a+1) + tuple(i for i in range(2, k+3) if i != a+1)
            B = (1,) + tuple(j for i in range(2, 2*k+1, 2) for j in (i+1, i))
            sig = lift(4*k, H, A, B)
            check(sig and (sig, k, comb(k, a-1)) in expansion(4*k, H))
            if k == a == 2:
                check(code(sig) == (1, 5, 6, 6, 2, 2, 1, 0, 0, 0))
    print("controls: 13524 and 14 binomial instances through k=5 passed")
    transfers.cache_clear()


def census(limit):
    for n in range(4, limit+1):
        histogram, first, terms = Counter(), {}, 0
        for H in all_two(n):
            out = list(expansion(n, H))
            check(len({s for s, d, c in out}) == len(out))
            check(sum(d == 0 and c == 1 for s, d, c in out) == 1)
            terms += len(out)
            maximum = max(c for s, d, c in out)
            histogram[maximum] += 1
            if maximum > 1 and (n <= 8 or maximum not in first):
                sig, degree, c = min(t for t in out if t[2] == maximum)
                print("  w", state(n, H), "H", H, "code", code(sig), "term", c, "* q^", degree)
                first[maximum] = H
        check(sum(histogram.values()) == 3**(n-1) - n*2**(n-1) + comb(n, 2))
        print("n", n, "states", sum(histogram.values()), "terms", terms,
              "max histogram", dict(sorted(histogram.items())), flush=True)


if __name__ == "__main__":
    controls()
    census(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
