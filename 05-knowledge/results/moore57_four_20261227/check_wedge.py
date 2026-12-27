"""Exact finite tests for WEDGE.md. Standard library, Python 3.9+."""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def bits(x):
    return bin(x)[2:] if x else ""


def value(word):
    return int(word or "0", 2)


def rc(word):
    return "".join("1" if z == "0" else "0" for z in reversed(word))


def ell(x):
    if not x:
        return 0
    k = x // 2
    return ell(k) + (1 - k % 2 if x % 2 else k)


def square(x, y):
    h = 2*x*y + ell(x) + ell(y)
    a, b = x+1-y%2, y+1-x%2
    return h, h+a, h+b, h+a+b


def path_counts(prefix, suffix):
    m = len(prefix) + len(suffix) + 1
    n = m + 1
    counts = []
    for fw, bw in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        mat = [[i < j for j in range(n)] for i in range(n)]
        for i, bit in enumerate(prefix+"*"+suffix):
            mat[m][i], mat[i][m] = ((fw, bw) if bit == "*" else
                                    (int(bit), 1-int(bit)))

        @lru_cache(None)
        def paths(i, left):
            if not left:
                return 1
            return sum(paths(j, left ^ (1 << j)) for j in range(n)
                       if mat[i][j] and (left >> j) & 1)

        counts.append(sum(paths(i, ((1 << n)-1) ^ (1 << i)) for i in range(n)))
    return tuple(counts)


def test_gains():
    checked = 0
    for m in range(6):
        for letters in product("01", repeat=m):
            word = "".join(letters)
            for p in range(m+1):
                u, v = word[:p], word[p:]
                assert path_counts(u, v) == square(value(rc(v)), value(u))
                checked += 1
    print("all ordered spine words, 0 through 5 unmarked sites:", checked)
    for a, b in product(range(101), repeat=2):
        if (a+b) % 2 or not a+b:
            continue
        candidates = [(x, y) for x in (a-1, a) for y in (b-1, b)
                      if min(x, y) >= 0 and x+1-y%2 == a and y+1-x%2 == b]
        assert len(candidates) == (1 if not a*b else 2)
        if a*b:
            assert any(x and y for x, y in candidates)
    for k in range(1, 9):
        r = 1 << k
        assert square(1, r) == (3*r+1, 3*r+3, 4*r+1, 4*r+3)
    print("x=1, y=8, prefix and suffix:", bits(8), rc(bits(1)),
          "corners:", path_counts(bits(8), rc(bits(1))))


def test_shells():
    top = 256**2 - 1
    phi = list(range(top+1))
    prime = [False] * (top+1)
    odd_power = [False] * (top+1)
    for p in range(2, top+1):
        if phi[p] != p:
            continue
        prime[p] = True
        for q in range(p, top+1, p):
            phi[q] -= phi[q] // p
        if p % 2:
            v = p
            while v <= top:
                odd_power[v] = True
                v *= p
    circle = [0] * (top+1)
    for a in range(1, isqrt(2*top)+1, 2):
        for b in range(a+2, isqrt(2*top-a*a)+1, 2):
            if gcd(a, b) == 1:
                circle[(a*a+b*b)//2] += 1
    marked = []
    for q in range(2, top+1):
        diamond = phi[q]//2 if q%2 else phi[q]
        if q <= 100:
            assert diamond == sum(gcd(a, 2*q) == 1 for a in range(1, q))
            if q%2:
                # Centered signed product +-1, modulo independent signs and swap.
                m = (q-1)//2
                tiles = [(x,y) for x in range(1,m+1) for y in range(x,m+1)
                         if x*y % q in (1, q-1)]
                neg = sum(x == y and x*x % q == q-1 for x,y in tiles)
                pos = sum(x == y and x*x % q == 1 for x,y in tiles)
                assert neg == circle[q]
                assert 2*len(tiles) == diamond + neg + pos
        if (diamond+circle[q]) % 2:
            marked.append(q)
        assert bool((diamond+circle[q]) % 2) == (q == 2 or odd_power[q])
        assert not (diamond%2 and circle[q]%2)
    powers = set()
    for r in range(2, isqrt(top)+1):
        v = r*r
        while v <= top:
            powers.add(v)
            v *= r
    assert [q for q in marked if q not in powers] == [q for q in range(top+1) if prime[q]]
    bank = [q for q in marked if q <= 100]
    print("odd joint parity up to 100:", len(bank), "extras:",
          [q for q in bank if q in powers])
    print("prime split (diamond, circle):", [q for q in bank if prime[q] and not circle[q]],
          [q for q in bank if prime[q] and circle[q]])
    print("up to", top, "joint parity marks:", len(marked), "primes:", sum(prime))


if __name__ == "__main__":
    test_gains()
    test_shells()
