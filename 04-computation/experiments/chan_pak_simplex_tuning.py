"""Exact checks of the discrete inputs for the fixed-size simplex construction."""
import sys
sys.dont_write_bytecode = True
from fractions import Fraction as Q
from math import factorial
from itertools import product
from chan_pak_consecutive_tripling import paths


def graph(word):
    n = len(word)
    rows = [((1 << n)-(2 << i)) | ((1-b) << n) for i, b in enumerate(word)]
    return tuple(rows+[sum(b << i for i, b in enumerate(word))])


def returned(t):
    # a -> B -> z -> a
    n = len(t)
    return tuple(w | 1 << (n+1) for w in t) + ((1 << n)-1, 1 << n)


def formula(w):
    m = len(w)
    # 2^(m+1) times the normalized two-slot expression
    return (1 << (m+1)) + sum(
        (3**(j-i-1)+1) << (m-j+i)
        for i, bit in enumerate(w) if bit
        for j in range(i+1, m) if w[j] == 0)


def greedy(x, length):
    bits = []
    for _ in range(length):
        b = int(x >= 1)
        bits.append(b)
        x = (x-b)*Q(3, 2)
        assert 0 <= x <= 3
    return tuple(bits)


def bounds():
    # Machin's formula, with alternating tails.
    def atan(n, k):
        return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(k))

    lo = 16*atan(5, 12)-4*atan(239, 13)
    hi = 16*atan(5, 13)-4*atan(239, 12)

    # Positive Taylor sum and geometric bound on the remaining ratios.
    def exp(x):
        t = sum(x**j/factorial(j) for j in range(26))
        return t, t+x**26/factorial(26)/(1-x/27)

    def log(x):
        y = (x-1)/(x+1)
        t = sum(2*y**(2*j+1)/(2*j+1) for j in range(28))
        return t, t+2*y**57/57/(1-y*y)

    e0, e1 = exp(Q(1))
    # Coarsen before exponentiating to keep integer sizes modest.
    scale = 10**10
    a = (e0*log(lo)[0]*scale)//1
    b = (e1*log(hi)[1]*scale)//1+1
    assert Q(2245, 100) < exp(Q(a, scale))[0] < exp(Q(b, scale))[1] < Q(2247, 100)
    assert Q(2314, 100) < exp(lo)[0] < exp(hi)[1] < Q(2315, 100)


if __name__ == "__main__":
    bounds()
    for length in range(1, 8):
        for w in product((0, 1), repeat=length):
            t = graph(w)
            assert paths(returned(t)) == paths(t)+formula(w)
    assert (paths(graph((1, 0, 0))), formula((1, 0, 0))) == (5, 32)
    for L in (8, 16, 32):
        W = Q(3, 4)*Q(3, 2)**(3*L-2)
        for j in range(33):
            target = 1+Q(j, 32)
            start = greedy(target, L)
            for mid in [(0,)*L, (1,)*L, (0, 1)*(L//2)]:
                scaled = Q(formula(start+mid+(0,)*L), 2**(3*L+1))/W
                assert abs(scaled-target) < 10*Q(2, 3)**L
    print("OK: 254 two-slot counts, four-site block, 297 tunings, rational interval bounds")
