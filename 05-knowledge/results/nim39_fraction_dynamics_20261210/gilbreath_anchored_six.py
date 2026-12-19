"""Anchored 210-wheel countermodels with actual winning source six."""
from itertools import product
from math import gcd
from random import Random

# At state (p,g,v) a digit records subtraction of y in bit 1 and
# subtraction of the new v in bit 0. Labels p are taken modulo 105.
X, P, A = (11, 2, 1), (8, 8, 5), (11, 14, 1)
B, C, U = (2, 2, 1), (11, 6, 1), (13, 1, 5)
F, E, V = (41, 6, 1), (47, 2, 1), (1, 6, 3)
PATHS = {
    "start": (1, "02020203022001102121213211212201"),
    "p1": (1, "21302232021212132103022001103031"),
    "p2": (2, "03021213030331021201231220130123"),
    "home": (2, "03021213030303012303120310330233"),
    "a0": (0, "00010001111111100011111110000000"),
    "a1": (1, "03031212030220131301112122012232"),
    "b4": (4, "02020211320203021202120310321132"),
    "b0": (4, "02020211320202021132020202121303"),
    "ab": (0, "00000000010111111111111111111111"),
    "ac": (0, "00010001110001111111111110101110"),
    "u4": (4, "20202021203103211320203021202113"),
    "ua": (4, "2020202113202020212031032121303"),
    "bf": (4, "020302120212031032113202021212"),
    "e0": (0, "00000011110000000101011111111110"),
    "ea": (0, "00000000000000000111011110111000"),
    "eb": (0, "00000000000111010111101111010111"),
    "av": (1, "03031213211213002313011033231300"),
    "cu": (4, "1"),
    "fe": (4, "12"),
    "end": (5, "0"),
}
# Start and end states of each explicit path. All paths have length 32
# except for the split special transitions and the final single digit.
EDGES = {
    "start": (X, P), "p1": (P, P), "p2": (P, P), "home": (P, A),
    "a0": (A, A), "a1": (A, A), "b4": (B, B), "b0": (B, A),
    "ab": (A, B), "ac": (A, C), "u4": (U, U), "ua": (U, A),
    "bf": (B, F), "e0": (E, E), "ea": (E, A), "eb": (E, B),
    "av": (A, V), "cu": (C, U), "fe": (F, E), "end": (V, (29, 14, 8)),
}


def walk(name):
    p, g, v = EDGES[name][0]
    y, digits = PATHS[name]
    for digit in map(int, digits):
        v += -y if digit & 2 else y
        g += -v if digit & 1 else v
        p = (p + 2*g) % 105
        assert v >= 0 and 1 <= g <= 24 and gcd(p, 105) == 1
        yield g
    assert (p, g, v) == EDGES[name][1]


def follow(g):
    """Return the wall, winning index, payments and forward directions."""
    choices, wall = [], []
    while len(g) > 1:
        wall.append(g[0])
        choices.append(g)
        g = [abs(x-y) for x, y in zip(g, g[1:])]
    wall.append(g[0])
    index, payments, directions = 0, [], []
    for t in range(len(choices), 0, -1):
        x, y = choices[t-1][index:index+2]
        assert x != y
        if min(x, y):
            payments.append((t, min(x, y)))
        directions.append(x < y)
        index += x < y
    return wall, index, payments[::-1], directions[::-1]


def compressed(m, bits):
    s = 2**m - 1
    assert m >= 3 and len(bits) == 2**(m-2)-1 and sum(bits) % 2 == 0
    z = [0]*(s+1)
    z[0] = z[s-1] = z[s] = 1
    for i, b in enumerate(bits):
        z[4*i+2] = z[4*i+4] = b
    for j in range(m):
        for i in range(s+1):
            if i & (1 << j):
                z[i] ^= z[i ^ (1 << j)]
    assert z[-2:] == [0, 1]
    assert z[:-2:2] == z[1:-2:2]
    w = [0, 1, 2] + [1+3*b for b in z]
    wall, source, payments, path = follow(w)
    assert w[source] == 4 and 3 <= source < s+2
    assert payments == [(1, 1), (s+1, 1)]
    assert wall[-4:] == [1, 0, 0, 2] and max(wall[:-1]) == 1
    return w, source, path


def code(w, source, q):
    assert q >= 32 and q & (q-1) == 0
    r = q//32-1
    yield from ["start"] + ["p1"]*r + ["p2"]*r + ["home"]
    state = A
    for i in range(3, len(w)-2, 2):
        if state == E:
            yield from ["e0"]*r + ["eb" if w[i] == 4 else "ea"]
        else:
            yield from ["a0"]*r + ["ac" if i == source else
                                    "ab" if w[i] == 4 else "a0"]
        state = A
        if w[i] == 1:
            yield from ["a1"]*(r+1)
        elif source == i:
            yield from ["cu"] + ["u4"]*r + ["ua"]
        elif source == i+1:
            yield from ["b4"]*r + ["bf", "fe"]
            state = E
        else:
            yield from ["b4"]*r + ["b0"]
    yield from (["e0"]*r + ["ea"] if state == E else ["a0"]*(r+1))
    yield from ["a1"]*r + ["av", "end"]


def check(m, bits, q):
    s = 2**m-1
    w, source, path = compressed(m, bits)
    state, g = X, [1, 1, 2]
    for name in code(w, source, q):
        assert EDGES[name][0] == state
        g.extend(walk(name))
        state = EDGES[name][1]
    n = (s+3)*q+3
    assert len(g) == n+1
    row = g
    for _ in range(3):
        row = [abs(x-y) for x, y in zip(row, row[1:])]
    assert row[::q] == w and sum(row) == sum(w)
    wall, actual, payments, directions = follow(g)
    assert wall[-1] == 2 and max(wall[:-1]) == 1
    assert n-1-wall[:-1][::-1].index(1) == (s+1)*q+2
    assert payments == [(1, 1), (2, 1), (q+3, 1), ((s+1)*q+3, 1)]
    assert directions[3:] == [d for d in path for _ in range(q)]
    assert g[actual] == 6
    turns = sum(a != b for a, b in zip(path[1:s], path[2:s]))
    return turns, (source-3) % 2


if __name__ == "__main__":
    for name in EDGES:
        expected = {"cu": 1, "fe": 2, "bf": 30, "ua": 31, "end": 1}
        assert len(list(walk(name))) == expected.get(name, 32)
    for m in (3, 4, 5):
        data = [check(m, b, 32)
                for b in product((0, 1), repeat=2**(m-2)-1) if sum(b) % 2 == 0]
        print(m, "count", len(data), "max turns", max(data)[0],
              "second of pair", sum(b for _, b in data))
    rng = Random(617)
    for m, q in ((4, 128), (6, 64)):
        bits = [rng.randrange(2) for _ in range(2**(m-2)-2)]
        print(m, q, check(m, bits+[sum(bits) % 2], q))

    # An actual consecutive-prime interval, with no earlier safety.
    from math import isqrt
    primes = [v for v in range(225535619, 225535802, 2)
              if all(v % j for j in range(3, isqrt(v)+1, 2))]
    gaps = [(y-x)//2 for x, y in zip(primes, primes[1:])]
    assert gaps == [1, 3, 11, 10, 5, 6, 1, 5, 13, 6, 20, 10]
    wall, source, payments, path = follow(gaps)
    assert wall == [1, 2, 6, 1, 2, 1, 2, 2, 2, 1, 1, 2]
    assert primes[source:source+2] == [225535679, 225535691]
    assert payments == [(1, 1), (2, 1), (3, 1), (11, 1)]
    assert "".join(str(int(d)) for d in path) == "01010010011"
    assert [j for j in range(4, 10) if path[j-1] != path[j]] == [4, 6, 7, 9]

    # Earlier local safety, the same opening 6 -> 4 -> 3 and payment dates.
    for first, last, expected, wall_bits, route, free, holes in [
        (1695352277, 1695352429, [1,2,3,1,3,2,6,7,8,9,10,14,10],
         "1101001110002", "100001001111", [5,6,8], [7,11,16,22,23,31,37]),
        (12275021747, 12275021833, [1,2,4,3,2,6,7,8,4,5,1],
         "11101101102", "1001010011", [3,4,5,6,8], [7,11,12,14,16,18,18])
    ]:
        primes = [v for v in range(first, last+1, 2)
                  if all(v % j for j in range(3, isqrt(v)+1, 2))]
        assert primes[0] == first and primes[-1] == last
        g = [(y-x)//2 for x, y in zip(primes, primes[1:])]
        assert g == expected
        wall, source, payments, path = follow(g)
        assert wall == list(map(int, wall_bits))
        assert g[source] == 6 and payments == [(1, 2), (2, 1), (9, 1)]
        assert path == list(map(int, route))
        assert [j for j in range(3, 9) if path[j-1] != path[j]] == free
        counts = []
        i = source
        for j, d in enumerate(path[:8], 1):
            i -= int(d)
            if j >= 2:
                counts.append(sum(a % 3 != 0 for a in range(
                    primes[i], primes[i+j+1]+1, 2)) - (j+2))
        assert counts == holes
        print(first, "turns", free, "holes", counts)
