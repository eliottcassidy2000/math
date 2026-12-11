"""Exact Brieskorn signature of the two coprime new axes, by integer slices."""
from collections import Counter
from math import gcd, prod


RANKS = (2, 3, 6, 18, 36)


def rank_spectrum():
    histogram = {0: 1}
    for r in RANKS:
        next_histogram = Counter()
        for s, count in histogram.items():
            for j in range(1,r):
                next_histogram[s+36*j//r] += count
        histogram = next_histogram
    assert sum(histogram.values()) == 5950
    assert sum(count for s,count in histogram.items() if s%36 == 0) == 162
    assert sum(count for s,count in histogram.items() if s%36 == 18) == 162
    return histogram


def signature(p, q):
    assert gcd(36,p*q) == gcd(p,q) == 1
    counts = Counter()
    denominator = 36*p
    for s,count in rank_spectrum().items():
        for i in range(1,p):
            level, left = divmod(s*p+36*i, denominator)
            first, residue = divmod(q*(denominator-left),denominator)
            assert residue and 0 <= first < q
            counts[level] += first*count
            counts[level+1] += (q-1-first)*count
    assert sum(counts.values()) == prod(d-1 for d in (*RANKS,p,q))
    assert all(counts[k] == counts[6-k] for k in range(7))
    sig = sum((-1)**k * value for k,value in counts.items())
    assert sig % 8 == 0
    return sig, (sig//8) % 992, 992//gcd(sig//8,992)


def direct_small(p,q):
    bins = Counter()
    for s,count in rank_spectrum().items():
        for j in range(1,p):
            for k in range(1,q):
                n, rem = divmod(s*p*q+36*(q*j+p*k),36*p*q)
                assert rem
                bins[n] += count
    return sum((-1)**n*freq for n,freq in bins.items())


if __name__ == '__main__':
    rows = {(19,37):(-614176,604,248), (5,17):(-71240,23,992),
            (257,65537):(-14707502960,18,496)}
    for (p,q),expected in rows.items():
        result = signature(p,q)
        assert result == expected
        if p < 250:
            assert result[0] == direct_small(p,q)
        print((p,q), 'signature, oriented class mod 992, order:',result)
