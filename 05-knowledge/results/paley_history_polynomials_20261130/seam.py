"""Reproduce the two-card seam and the Golay equal-weight gain spectrum."""
from functools import cache
from collections import Counter
from math import gcd


def paley(p):
    residues = {i * i % p for i in range(1, p)}
    return [sum(1 << j for j in range(p) if (j - i) % p in residues)
            for i in range(p)]


def path_count(rows):
    @cache
    def start(v, available):
        if not available:
            return 1
        candidates = rows[v] & available
        total = 0
        while candidates:
            bit = candidates & -candidates
            candidates -= bit
            total += start(bit.bit_length() - 1, available ^ bit)
        return total

    full = (1 << len(rows)) - 1
    return sum(start(v, full ^ (1 << v)) for v in range(len(rows)))


def extend(rows, outgoing):
    return [row | (int(not outgoing >> i & 1) << len(rows))
            for i, row in enumerate(rows)] + [outgoing]


def two_card_check():
    for p in (3, 7, 11, 23):
        rows = paley(p)
        if p == 23:
            # Recomputed at full order by HISTORIES-paley.cpp.
            h, d = 15760206976379349, 1260053371878063
        else:
            h = path_count(rows)
            d, rem = divmod(path_count(extend(rows, 1)) - h, p - 1)
            assert rem == 0
        t = h // p
        linear, skew = 2 * t + (p - 1) * d, 2 * d - 4 * t
        print(f'P{p}  H={h}  d={d}  L={linear}  K={skew}  gcd={gcd(linear,skew)}')
        samples = (range(1 << p) if p == 3 else [0, 1, 2, 7, 10, 31, 127])
        if p <= 7:
            for x in samples:
                for y in samples:
                    imbalance = sum(
                        ((rows[i] & y).bit_count() if x >> i & 1 else 0) -
                        ((rows[i] & x).bit_count() if y >> i & 1 else 0)
                        for i in range(p))
                    predicted = linear * (y.bit_count() - x.bit_count()) + skew * imbalance
                    base = extend(rows, x)
                    actual = path_count(extend(base, y)) - path_count(extend(base, y | (1 << p)))
                    assert actual == predicted


def span(rows):
    words = {0}
    for row in rows:
        if row not in words:
            words |= {row ^ word for word in words}
    return sorted(words)


def even_code_spectrum():
    p = 23
    full = (1 << p) - 1
    rows = paley(p)
    codes = [span([full ^ r for r in side])
             for side in (rows, [full ^ row ^ (1 << i) for i, row in enumerate(rows)])]
    assert len(codes[0]) == len(codes[1]) == 2048 and set(codes[0]) & set(codes[1]) == {0}
    alphabets = []
    for right in codes:
        by_weight = {s: [word for word in right if word.bit_count() == s] for s in (0, 8, 12, 16)}
        values = Counter()
        for x in codes[0]:
            coeff = [(row & x).bit_count() * -2 + x.bit_count() - ((x >> i) & 1)
                     for i, row in enumerate(rows)]
            def subset_sums(coefficients):
                sums = [0]
                for c in coefficients:
                    sums += [val + c for val in sums]
                return sums
            lo, hi = subset_sums(coeff[:11]), subset_sums(coeff[11:])
            for y in by_weight[x.bit_count()]:
                values[lo[y & 2047] + hi[y >> 11]] += 1
        alphabets.append(sorted(values))
        print('equal-weight oriented imbalances', sorted(values), 'pairs', sum(values.values()))
    return alphabets


if __name__ == '__main__':
    two_card_check()
    even_code_spectrum()
