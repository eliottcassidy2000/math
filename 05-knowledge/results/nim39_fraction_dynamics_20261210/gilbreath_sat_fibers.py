"""Exact integer and half-integer checks of the radius-two SAT construction."""
from itertools import product

from gilbreath_sat_switches import compile_cnf, physical


def radius(ds):
    r = 0
    for d in ds:
        r = max(d, r-d)
    return r


def excess(ds):
    """Counts on unit bands, represented by their half-integer midpoints."""
    e = [0]*8
    for d in ds:
        e = [(e[d+j] if d+j < len(e) else 0) +
             (1+e[d-1-j] if j < d else 0) for j in range(8)]
    assert sum(e) == sum(ds)
    return e


def fold(x, ds):
    for d in ds:
        x = abs(x-d)
    return x


def main():
    clauses = list(product((1, -1), (2, -2), (3, -3)))
    checked = full = yes = 0
    for c1, c2 in product(clauses, repeat=2):
        word, n = compile_cnf([c1, c2])
        fixed = None
        count = 0
        for bits in product((0, 1), repeat=n):
            h, drivers, phase = physical(word + [3, 3, 5, 4, 2, 1],
                                         [2*b for b in bits])
            ds = [1] + drivers
            s = sum(ds)
            assert phase == 1 and h[-1] == 1 and h[-2] in (0, 2)
            assert (radius(ds[:-1]), radius(ds)) == (2, 1)
            e = excess(ds[:-1])
            assert all(x > 0 for x in e[:2]) and not any(e[2:])
            assert e[1] % 2 == (h[-2] == 2)
            count += e[1] % 2
            row = tuple(abs(a-b) for a, b in zip(ds, ds[1:]))
            data = s, row, tuple(d % 2 for d in ds)
            if fixed is None:
                fixed = data
            assert data == fixed
            if c1 == c2 and c1 in (clauses[0], clauses[-1]):
                for x in range(s+3):
                    assert fold(x, ds) == ((s-x) % 2 if x <= s else x-s)
                full += 1
            checked += 1
        expected = sum(all(any(b[abs(l)-1] == (l > 0) for l in c)
                           for c in (c1, c2)) for b in product((0, 1), repeat=3))
        assert count == expected
        yes += count
    print("assignments / full breakpoint checks / successful assignments",
          checked, full, yes)


if __name__ == "__main__":
    main()
