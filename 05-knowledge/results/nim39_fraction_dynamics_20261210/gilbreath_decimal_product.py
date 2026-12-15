"""Two actual sign twins, then an illustration of the valuation test."""
from itertools import product
from math import isqrt, prod


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def window(start, gaps, height, expected):
    w = [n for n in range(start, start+151) if prime(n)]
    assert len(w) == 5 and tuple(b-a for a, b in zip(w, w[1:])) == gaps
    assert [n % 10 for n in w] == [3, 7, 7, 9, 3]
    g = gaps
    for signs in ("++-", "-+", "+"):
        diff = [b-a for a, b in zip(g, g[1:])]
        assert "".join("+" if d > 0 else "-" if d < 0 else "0" for d in diff) == signs
        g = list(map(abs, diff))
    assert g == [height]
    u = [p-start+start % 10 for p in w[1:-1]]
    assert prod(w[1:-1]) % 100 == prod(u) % 100 == 71
    assert u[0]*prod(u[1:])**5 % 100 == expected
    print(w, u, height, expected)


def classification():
    # The quotient modulo 10 depends only on exponents mod 10 up to a unit.
    for m in range(1, 5):
        for e in product((1, 5, 9, 13, 17), repeat=m):
            possible = {0}
            for d in e:
                possible = {(s+d*i) % 5 for i in range(1, 5) for s in possible}
            ok = sum(e) % 2 == 1 and 0 not in possible
            assert ok == (m % 2 == 1 and sum(d % 5 != 0 for d in e) == 1)
    print("character test passed through four sites")


if __name__ == "__main__":
    window(316424683, (4, 50, 72, 24), 2, 51)
    window(164899223, (24, 50, 72, 4), 42, 11)
    classification()

