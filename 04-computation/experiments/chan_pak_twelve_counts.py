"""Exact small checks for the simultaneous Fibonacci-word count sieve."""
from math import isqrt
from chan_pak_berggren_children import FORMS, cost, ROWS


def heights(u, v):
    return [h + a*u + b*v for h, a, b in FORMS]


def trial(h):
    assert h > 1 and h % 2
    return next((p for p in range(3, isqrt(h)+1, 2) if h % p == 0), h)


def main():
    for p, r, t in [(3, 1, 1), (5, 0, 1), (7, 0, 2),
                    (11, 0, 2), (23, 0, 0), (101, 1, 0)]:
        assert all(h % p for h in heights(r, t))
    for p in [13, 17, 19, 29, 31, 37, 41, 43, 47]:
        sizes = set()
        for r in range(p):
            forbidden = {-(h+a*r)*pow(b, -1, p) % p for h, a, b in FORMS}
            assert forbidden == {t for t in range(p) if any(h % p == 0 for h in heights(r, t))}
            sizes.add(len(forbidden))
            for t in range(p):
                if len(forbidden) == 12:
                    break
                forbidden.add(t)
            assert len(forbidden) == 12
        assert min(sizes) < 12
    for u in range(2**15):
        w = 0
        address = 0
        for i in bin(u)[2:]:
            w -= int(i)*((address+1)//2)
            address = 2*address+int(i)
        assert cost(u) == u-u%2+2*w
    for length in range(1, 9):
        for d in range(1, 16):
            for x in range(2**length):
                r = int(format(x, '0%db' % length)[::-1], 2)
                v = (d << (length+1)) + x
                assert cost(v) == cost(d)+d*((2 << length)-1-2*r)+cost(x)+d%2
                for k in (2, 5, 9):
                    assert cost(v << k) == ((1 << k)-1)*v+cost(v)+v%2
    for u, expected, indices in [(2688812320, 2640229696, [4, 8, 9, 10, 11]),
                                 (313043104, 306828280, [0, 4, 5, 6, 8, 10, 11])]:
        v = cost(u)
        assert v == expected and u % 4 == v % 4 == 0 and '11' not in bin(u)
        values = heights(u, v)
        a, p, b, twin = values[len(ROWS):]
        assert 9*p-11*a == 2*u+2 and twin == b+2
        assert [i for i, h in enumerate(values) if trial(h) == h] == indices
        print(u, [values[i] for i in indices], "septuples", 7*a, 7*p)


if __name__ == "__main__":
    main()
