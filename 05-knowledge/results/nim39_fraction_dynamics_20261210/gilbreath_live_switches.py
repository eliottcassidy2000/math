"""Nim cofactor coverage versus the switches that actually keep a three."""
from itertools import product
from math import log2
from random import Random


def diff(w):
    return [abs(y-x) for x, y in zip(w, w[1:])]


def probe(base, q, P):
    # Integrate base parity q-1 times. The new first bit in each step is free.
    f = [x % 2 for x in base]
    for j in range(q-1):
        v = [j & 1]
        for b in f:
            v.append(b ^ v[-1])
        f = v
    n = len(f)
    d = sum(x != y for x, y in zip(f, f[P:]))
    anchored = sum(x != f[i % P] for i, x in enumerate(f))
    assert anchored <= d*((n+P-1)//P)
    a = diff(base)
    # Actual initial switch coordinates, independent of binary Pascal charges.
    src = list(range(len(a)))
    run = []
    for i, x in enumerate(base):
        if x == 4:
            run.append(i if i == 0 or base[i-1] == 1 else run[-1])
        else:
            run.append(None)
    trials = mismatched = nonzero = 0
    for s in range(P-q+1):
        layer = [j for j, x in enumerate(a) if x]
        live = {src[j] for j in layer}
        labels = {run[i+(base[i] == 1)] for i in live}
        assert None not in labels
        assert len(layer) <= (s+1)*len(live)
        assert len(live) <= 2*len(labels)
        c = P-q-s
        shifts = [i for i in range(c+1) if not (i & ~c)]
        assert len(shifts) == 1 << c.bit_count()
        assert d <= len(shifts)*len(layer)
        assert d <= 2*(s+1)*len(shifts)*len(labels)
        for j in range(n-P):
            assert (f[j] ^ f[j+P]) == (sum(a[j+i] for i in shifts) % 2)
        trials += 1
        nonzero += d > 0
        # Does a surviving three have an actual switch outside its Lucas support?
        mismatched += any((src[j]-j) & ~s for j in layer)
        src = [src[j+(x < y)] for j, (x, y) in enumerate(zip(a, a[1:]))]
        a = diff(a)
    return trials, nonzero, mismatched


if __name__ == "__main__":
    totals = [0, 0, 0]
    def case(w, q):
        P = 1 << (q-1).bit_length()
        if len(w)+q-1 <= P:
            return
        for i, v in enumerate(probe(w, q, P)):
            totals[i] += v
    for length in range(2, 10):
        for word in product((1, 4), repeat=length):
            for q in range(2, 17):
                case(word, q)
    rng = Random(134135807)
    for _ in range(500):
        case([rng.choice((1, 4)) for _ in range(96)], rng.randrange(2, 66))
    print("tests, positive disagreements, non-Lucas actual sources", totals)
    alpha = 1/64
    exponent = 1/32-alpha*log2(alpha/14)-(1-alpha)*log2(1-alpha)
    print("upper exponent and lower exponent", exponent, 7/32)
    assert exponent < 7/32
