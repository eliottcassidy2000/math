"""Exact tests for research/gilbreath-folded-cone-rank.md."""

from itertools import product
from math import isqrt, prod
from random import Random


def require(value):
    if not value:
        raise AssertionError("folded cone check failed")


def advance(word):
    return word ^ (word >> 1)


def bounds(z):
    h = len(z)
    r = h.bit_length() - 1
    require(1 << r == h and min(z) > 0)
    v = prod(z)
    require(sum(z) >= 3**r and v*v >= h**h)
    for a in (1, 2, 3):
        require((1 << (r*a))*sum((v//x)**a for x in z) <= ((1 << a)+1)**r * v**a)


def history(word, h):
    z = []
    for _ in range(h):
        z.append((word & ((1 << (3*h-2))-1)).bit_count())
        word = advance(word)
    return z


def rank(words):
    basis = {}
    for w in words:
        while w:
            p = w.bit_length()
            if p not in basis:
                basis[p] = w
                break
            w ^= basis[p]
    return len(basis)


def masks():
    rng = Random(113)
    for h in (1, 2, 4, 8, 16, 32, 64):
        size = 4*h-3
        inputs = (range(1 << size) if h <= 4 else
                  (rng.getrandbits(size) for _ in range(2048)))
        kept = 0
        for x in inputs:
            # At t=h-1 every coefficient from 0 to h-1 is odd.
            if ((x >> (h-1)) & ((1 << h)-1)).bit_count() & 1:
                bounds(history(x, h))
                kept += 1
        pulse = history(1 << (h-1), h)
        require(pulse == [1 << t.bit_count() for t in range(h)])
        require(history(1, h) == [1]*h)
        print("height, nonzero final site", h, kept)


def local_rank():
    # Use periods 1,2,6 instead of the factorial bound. They are common
    # periods for all nonzero constant-term filters of degree <R here.
    for r, h in ((1, 1), (2, 2), (3, 6)):
        checked = 0
        for x in range(1 << (h+2*r)):
            if ((x >> r) ^ (x >> (r+h))) & 1:
                cols = [(x >> i) & ((1 << (h+r+1))-1) for i in range(r)]
                require(rank(cols) == r)
                checked += 1
        print("local shifts, mismatch cases", r, checked)
    # Period one need not suffice when R=3.
    require(rank([0b10101, 0b01010, 0b10101]) == 2)


def actual():
    limit = 100000
    ok = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if ok[p]:
            ok[p*p::p] = bytes((limit-p*p)//p+1)
    primes = [i for i in range(3, limit+1, 2) if ok[i]]
    gaps = [(b-a)//2 for a, b in zip(primes, primes[1:])]
    require((7, 11, 13) == tuple(primes[2:5]))
    require((17, 19, 23) == tuple(primes[5:8]))
    require(gaps[3]-gaps[2] == -1 and gaps[6]-gaps[5] == 1)
    m = 128
    starts = (500, 3000, 6000)
    intervals = [gaps[i:i+8*m] for i in starts]
    rows = []
    for t in range(m+1):
        words = []
        for g in intervals:
            bits = sum((x & 1) << j for j, x in enumerate(g))
            for d in (0, 1):
                words.append((bits >> d) & ((1 << (6*m))-1))
        if t < m:
            require(rank(words+[(1 << (6*m))-1]) == 7)
        else:
            require(rank([(x >> (3*m)) & 0xffff for x in words]) == 6)
        if rows:
            for u, v in zip(rows[-1], words):
                require((advance(u) ^ v) & ((1 << (6*m-1))-1) == 0)
        rows.append(words)
        intervals = [[abs(b-a) for a, b in zip(g, g[1:])] for g in intervals]
    tests = 0
    for coeff in product((0, 1), repeat=6):
        if not any(coeff):
            continue
        weights = []
        for row in rows[:-1]:
            v = 0
            for x, b in zip(row, coeff):
                if b:
                    v ^= x
            weights.append(v.bit_count())
        for a in range(8):
            stride = 1 << a
            for start in range(stride):
                bounds(weights[start::stride])
                tests += 1
    print("prime control dates, independent rows, samples", m, len(words), tests)


if __name__ == "__main__":
    masks()
    local_rank()
    actual()
