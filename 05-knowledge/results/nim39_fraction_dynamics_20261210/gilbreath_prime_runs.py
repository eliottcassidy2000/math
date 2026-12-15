"""Finite checks for GILBREATH-PRIME-RUNS.md. Python 3.10+, standard library."""
from itertools import product
from math import isqrt


def diff(w):
    return tuple(abs(a - b) for a, b in zip(w, w[1:]))


def check_resets(limit=16):
    cuts = reset_cuts = exact_cuts = 0
    for m in range(2, limit + 1):
        for b in product((0, 1), repeat=m):
            y = b
            for k in range(1, m):
                y = diff(y)
                cuts += 1
                good, bad = [], []
                for i, t in enumerate(y):
                    if t == 0:
                        (bad if any(v != b[i] for v in b[i + 1:i + k + 1])
                         else good).append(i)
                if not good:
                    continue
                reset_cuts += 1
                P = 1 << (k - 1).bit_length()
                if not bad:
                    exact_cuts += 1
                    for p, q in zip(good, good[1:]):
                        L = q - p - 1
                        assert L % P == 0
                        assert b[q] ^ b[p] == ((L // P) & 1 if k == P else 0)
                        for j in range(L + k):
                            assert b[p + 1 + j] ^ b[p] == int((j & k) == k)
                if k == P:
                    continue
                J = 1 << k.bit_count()
                classes = {a % P for a in bad}
                for c in {b[p] for p in good}:
                    assert (m - b.count(c)) * J <= 4 * m * (1 + len(classes))
                c = b[good[0]]
                if all(b[p] == c for p in good):
                    cover = {(a - v) % P for a in classes for v in range(P)
                             if v & (P - k) == v}
                    outside = sum(v != c and i % P not in cover
                                  for i, v in enumerate(b))
                    assert outside * J <= m + k
    print("binary cuts, with resets, all reset:", cuts, reset_cuts, exact_cuts)


def check_integer_tolls(limit=7):
    # Entries in row zero range from 0 to 4. Row one starts each winner.
    tested = 0
    for b in product(range(5), repeat=limit):
        word = diff(b)
        paid = (False,) * len(word)
        for k in range(1, limit):
            for i, h in enumerate(word):
                if h > 0 and not h % 2:
                    parity = {v % 2 for v in b[i:i + k + 1]}
                    assert paid[i] == (len(parity) > 1)
                    tested += 1
            paid = tuple(paid[i + int(a < c)] or bool(min(a, c) % 2)
                         for i, (a, c) in enumerate(zip(word, word[1:])))
            word = diff(word)
    assert diff(diff(diff((0, 0, 0, 4, 3, 0, 0, 4, 0)))) == (4, 1, 1, 1, 1, 4)
    print("positive even integer winners:", tested)


def check_prime_pairs(N=65536, max_shift=256):
    cap = 1000000
    sieve = bytearray([1]) * (cap + 1)
    for p in range(2, isqrt(cap) + 1):
        if sieve[p]:
            sieve[p * p::p] = b"\0" * ((cap - p * p) // p + 1)
    z = [1 if p % 4 == 1 else -1 for p in range(3, cap + 1, 2) if sieve[p]][:N]
    assert len(z) == N
    sums = [0]
    for v in z:
        sums.append(sums[-1] + v)
    n = max(range(N + 1), key=lambda i: abs(sums[i]))
    sign = 1 if sums[n] > 0 else -1
    assert n >= 3 * max_shift
    lowest = n
    bound = abs(sums[n]) - max(map(abs, sums[:3 * max_shift]))
    for d in range(1, max_shift + 1):
        x = max_shift
        u = x + (n - x) % (2 * d)
        same = opposite = 0
        for j in range(u, n, 2 * d):
            for i in range(j, j + d):
                if z[i] == z[i + d] == sign:
                    same += 1
                elif z[i] == z[i + d] == -sign:
                    opposite += 1
        assert 2 * (same - opposite) == sign * (sums[n] - sums[u])
        assert 2 * same >= bound
        lowest = min(lowest, same)
    print("prefix length, oriented sign, bound, minimum:", n, sign, (bound + 1) // 2, lowest)


if __name__ == "__main__":
    check_integer_tolls()
    check_prime_pairs()
    check_resets()
