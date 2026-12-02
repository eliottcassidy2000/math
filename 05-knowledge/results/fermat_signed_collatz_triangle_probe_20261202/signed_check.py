"""Integer checks for the signed first-exit tree and its Fermat-number test."""

from collections import Counter
from math import comb


def v2(x):
    return (x & -x).bit_length()-1


def oddpart(x):
    return x >> v2(x)


def advance(x, sign):
    return oddpart(3*x+sign)


def exact_landing(t):
    return oddpart(3**t+1)


def overshoot_landing(t):
    return 3**t+2


def predicted(k):
    counts = Counter()
    for t in range((k+1)//2, k+1):
        counts[exact_landing(t)] += comb(t, k-t)
    for t in range(k//2+1, k+1):
        counts[overshoot_landing(t)] += comb(t-1, k-t)
    return counts


def direct(k):
    counts = Counter()
    stack = [((1 << k)+1, k)]
    while stack:
        x, depth = stack.pop()
        for sign, cost in ((-1, 1), (1, 2)):
            y = advance(x, sign)
            if cost >= depth:
                counts[y] += 1
            else:
                stack.append((y, depth-cost))
    return counts


def fib(k):
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a+b
    return a


def overshoot_witnesses(n):
    m = 1 << n
    modulus = (1 << m)+1
    tau = 1 << (m-n-1)
    unit = pow(3, tau, modulus)
    return [u*tau for u in range(1, 2*m, 2) if pow(unit, u, modulus) == modulus-2]


MINUS = ((1,), (5, 7), (17, 25, 37, 55, 41, 61, 91))
KNOWN = {v: cycle[0] for cycle in MINUS for v in cycle}


def first_known_minus(n, limit=3000):
    x = (1 << (1 << n))+1
    for t in range(limit+1):
        if x in KNOWN:
            return t, x, KNOWN[x]
        x = advance(x, -1)
    raise ValueError("no known cycle reached within the supplied bound")


def main():
    for cycle in MINUS:
        assert [advance(x,-1) for x in cycle] == list(cycle[1:]+cycle[:1])
    for k in range(1, 23):
        counts = predicted(k)
        assert counts == direct(k)
        assert len(counts) == k+1 and sum(counts.values()) == fib(k+2)
    print("all exit words through k=22 agree with their endpoint multiplicities")
    levels = [set(predicted(1 << n)) for n in range(8)]
    for j in range(8):
        for n in range(j+1, 8):
            expected = {exact_landing(1 << j)} if n == j+1 else set()
            if j == 0 and n in (1,2):
                expected.add(5)
            assert levels[j] & levels[n] == expected
    assert [sorted(lev & KNOWN.keys()) for lev in levels[:5]] == [
        [1,5], [1,5], [5,7,41], [41,61], []]
    print("exact intersections of the first eight Fermat boundary images")
    for n, answer in enumerate((1,6,176,22528), 1):
        assert overshoot_witnesses(n) == [answer]
        m = 1 << n
        p = (1 << m)+1
        assert next(t for t in range(1,p) if pow(3,t,p) == p-2) == answer
        print("Fermat index", n, "overshoot witness", answer)
    for n in range(5, 10):
        assert not overshoot_witnesses(n)
    for n, factor, multiple in ((5,6700417,558368),(6,274177,4896)):
        assert ((1 << (1 << n))+1) % factor == 0
        assert pow(3,multiple,factor) == 1 and v2(multiple) < n+1
        assert pow(-2,1 << n,factor) == factor-1
    expected = [(1,1,1),(0,5,5),(0,17,17),(29,61,17),(82,61,17),
                (185,37,17),(282,61,17),(648,1,1),(978,1,1),(2446,7,5)]
    assert [first_known_minus(n) for n in range(10)] == expected
    print("first fixed-minus entrance (steps, value, cycle minimum):", expected)


if __name__ == "__main__":
    main()
