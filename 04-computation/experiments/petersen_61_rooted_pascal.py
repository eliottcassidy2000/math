"""Exact modular single-split rooted read certificates. Imports path orbit data."""
from petersen_twelve_rooted_cubics import (
    MASKS, NAMES, PERMS, SPLITS, coefficients, edges, require, signs,
)
from itertools import product


def quadratic(v, w):
    """Coefficients of twice Q, where Q = sum(z**2)/2 and z = R/2."""
    _, y, _ = w
    path = list(edges(*w))
    out = [[0]*3 for _ in NAMES]
    for pi in PERMS:
        def f(i, j):
            return v[pi[i]][pi[j]]
        z = sum(f(i, j) for i, j in path)//2
        lap = sum(f(i, (i+1) % 5) + (1 if y > 0 else -1)*f(i, (i+2) % 5)
                  for i in NAMES)//2
        for k, coeff in enumerate((z*z, 2*z*lap, lap*lap)):
            out[pi[0]][k] += coeff
    require(all(a % 2 == (b+c) % 2 == 0 for a, b, c in out), w)
    return out


def values(data, i, t):
    for v, rows in data:
        m, q = rows[i]
        yield tuple(((a+b*t+c*t*t)//2, (d+e*t+f*t*t)//2, sum(s)//2)
                    for (a, b, c, _), (d, e, f), s in zip(m, q, v))


def spectrum(row, m, u, k, h):
    return tuple(sorted((u*x+k*y+h*z) % m for x, y, z in row))


def passes(states, m, coeff):
    for t, i in product(range(2*m), range(len(SPLITS))):
        seen = set()
        for row in states[t, i]:
            s = spectrum(row, m, *coeff)
            if s in seen:
                return False
            seen.add(s)
    return True


def integer_criterion(data, h):
    # An equality at positive t implies a nonzero paired constant
    # difference divisible by t unless the base spectra already coincide.
    bound = 220 + 8*abs(h)
    for t, i in product(range(bound+1), range(len(SPLITS))):
        seen = set()
        for row in values(data, i, t):
            key = tuple(sorted(x+h*z for x, _, z in row))
            if key in seen:
                return False
            seen.add(key)
    return True


def binary_checks(states):
    def complete_triples(m):
        return all(len({tuple(sorted((x % m, y % m, s) for x, y, s in row))
                        for row in states[t, i]}) == 12
                   for t, i in product(range(2*m), range(len(SPLITS))))

    require(not complete_triples(16) and complete_triples(32), "paired triples")
    for mask in (40, 41):
        row = states[6, 0][MASKS.index(mask)]
        require(sorted((x % 16, y % 16, s) for x, y, s in row) ==
                [(0, 10, 0)]*3 + [(6, 4, 1), (10, 4, -1)], mask)
    all32, even = range(32), range(0, 32, 2)
    for candidates in [product([1], all32, all32), product(even, [1], all32),
                       product(even, even, [1])]:
        require(not any(passes(states, 32, c) for c in candidates), "five bits")

    def pascal(b):
        return (1, b-1, 3*(b-1)**2-1)

    good = [b for b in range(64) if passes(states, 64, pascal(b))]
    require(good == [8, 10, 24, 26, 40, 42, 56, 58], good)
    require([m for m in (61, 63, 113, 127) if passes(states, m, pascal(56))]
            == [61, 63, 113], "shift 56")
    require([h for h in range(56) if passes(states, 56, (1, 3, h))]
            == [0, 14, 28, 42], "modulus 56")
    print("all six-bit Pascal shifts", good)


def main():
    data = []
    for mask in MASKS:
        v = signs(mask)
        data.append((v, [(coefficients(v, w), quadratic(v, w)) for w in SPLITS]))
    require([h for h in range(-2, 3) if integer_criterion(data, h)] == [-2],
            "integer corrections")
    states = {(t, i): tuple(values(data, i, t))
              for t, i in product(range(254), range(len(SPLITS)))}
    binary_checks(states)
    for m in range(2, 14):
        good = {coeff for coeff in product(range(m), repeat=3) if passes(states, m, coeff)}
        expected = {(u, k*u % m, 6*u % m) for u in range(1, 13) for k in (3, -3)}
        require(good == (expected if m == 13 else set()), (m, good))
    require([m for m in range(2, 18) if passes(states, m, (1, 1, 2))] == [17], 'Pascal')
    for m, coeff in [(13, (1, 3, 6)), (17, (1, 1, 2))]:
        print(m, [(mask, spectrum(states[5, 8][MASKS.index(mask)], m, *coeff))
                  for mask in (5, 40)])


if __name__ == '__main__':
    main()
