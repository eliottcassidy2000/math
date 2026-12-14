"""Exact finite examples for half-integer triangles and sampled prime boards."""
from math import gcd
from gilbreath_nested_staircases import odd_primes
from palette_8_knight import line_reading
from palette_8_knight import TOUR
from palette_8_two_losses import mul


def euclid(a, b):
    assert a & b & 1 and a != b
    g = gcd(a, b)
    A, B = sorted((a // g, b // g))
    u, v = (A+B)//2, (B-A)//2
    O, E, H = u*u-v*v, 2*u*v, u*u+v*v
    assert gcd(u, v) == 1 and (u+v) % 2
    assert H-E == A*A and H+E == B*B and O == A*B
    assert E % 4 == 0 and O*O+E*E == H*H
    i, j = (B+1)//2, (A+1)//2
    assert E == 2*(i+j-1)*(i-j)
    assert v % 2 == (b-a)//2 % 2 == (O-1)//2 % 2
    return O, E, H


def marks():
    seen = set()
    for j in range(72):
        e = 3+6*j
        a = 78557 * 2**e + 1
        b = 78557 * 3**((e+1)//2) + 2
        O, _, _ = euclid(a, b)
        bit = (O-1)//2 % 2
        assert (bit == 0) == (a % 5 == 0)
        seen.add((a % 19, bit))
    assert len(seen) == 6
    print("six (input mod 19, chart)", sorted(seen))
    print("113 to 127", euclid(113, 127))


def lift_tests():
    """Joint binary and odd lifts of each marked exponent, by modular powers."""
    def read(e, k, modulus):
        m = 1 << (k+4)
        a = 78557*pow(2, e, m) + 1
        b = 78557*pow(3, (e+1)//2, m*modulus) + 2
        s = (b*b-a*a) % m
        assert s % 16 == 0
        return s//16, b % modulus

    for base in range(3, 37, 6):
        for k in range(1, 11):
            n = 1 << k
            first = base
            while first < k+3:
                assert read(first, k, 1) != read(first+36*n, k, 1)
                first += 36
            vals = [read(first+36*j, k, 1)[0] for j in range(2*n)]
            assert len(set(vals[:n])) == n and vals[:n] == vals[n:]
        k, modulus = 3, (19*37)**2
        n = (1 << k)*19*37
        pairs = {read(base+36*j, k, modulus) for j in range(1, n+1)}
        assert len(pairs) == n and len({y for x, y in pairs}) == 703
    print("all six lifts, 1 to 10 bits, joint 8 x 19 x 37 period", n)


def insert(pivots, x):
    while x:
        k = x.bit_length()
        if k not in pivots:
            pivots[k] = x
            return True
        x ^= pivots[k]
    return False


def chart_examples(p, gaps):
    smallest = len(p)
    fewest = len(p)
    last = (0, 0)
    for P in range(1, 129):
        z = [(y-x)//2 % 2 for x, y in zip(p, p[P:])]
        diff = [x ^ y for x, y in zip(z, z[1:])]
        assert diff == [(x ^ y) & 1 for x, y in zip(gaps, gaps[P:])]
        smallest = min(smallest, sum(z), len(z)-sum(z))
        fewest = min(fewest, sum(diff))
        pivots = {}
        for i in range(len(z)-7):
            x = sum(z[i+j] << j for j in range(8))
            insert(pivots, 256+x)
            if len(pivots) == 9:
                last = max(last, (i+1, P))
                break
        assert len(pivots) == 9
        O, E, H = euclid(p[0], p[P])
        for i in range(1, 129):
            A, B, C = euclid(p[i], p[i+P])
            L = H*C-O*A-E*B
            assert 2*L == (p[i-1]*p[i+P]-p[i]*p[i+P-1])**2
            assert L % 8 == 2*diff[i-1]
            O, E, H = A, B, C
    print("minimum chart size, switches, latest full rank (windows, lag)",
          smallest, fewest, last)


def pascal8(x):
    out = 0
    for a in range(8):
        for j in range(8):
            if j & a == j:
                out ^= ((x >> (8*j)) & 255) << (8*a)
    return out


def scan(board):
    word = 0
    for i in range(8):
        for j in range(8):
            if (board >> (8*i+j)) & 1:
                word ^= (1 << i) | (1 << (8+j)) | (1 << (23+j-i)) | (1 << (31+i+j))
    return word


def mesh_ranks():
    """Map each cell and ordinary line to a polynomial on the base row."""
    expected = [15, 22, 29, 32, 39, 39, 37, 39]
    for k in range(1, 9):
        line = [0]*46
        cells = []
        for i in range(64):
            a, b = divmod(i, 8)
            p = 1 << b
            for _ in range(a*k):
                p ^= p << 1
            cells.append(p)
            for j in range(46):
                if (scan(1 << i) >> j) & 1:
                    line[j] ^= p
        pivots = {}
        for x in line:
            insert(pivots, x)
        rank = len(pivots)
        assert rank == expected[k-1]
        probes = []
        for i, j in zip(TOUR, TOUR[1:] + TOUR[:1]):
            if insert(pivots, cells[i] ^ cells[j]):
                probes.append((i, j))
        assert len(pivots) == 8+7*k
        print("mesh, line rank, extra knight edges", k, rank, len(probes))


def boards(gaps):
    # Integer absolute differences, before any reduction mod two.
    ds = (1, 2, 4, 8, 16, 32, 64)
    ts = (0, 1, 6, 27)
    wanted = {t+8*d*a for d in ds for a in range(8) for t in ts}
    row, rows = gaps, {}
    for t in range(max(wanted)+1):
        if t in wanted:
            rows[t] = bytes(x & 1 for x in row)
        row = [abs(x-y) for x, y in zip(row, row[1:])]
    for t in ts:
        counts = []
        for d in ds:
            pivots, line_pivots = {}, {}
            for i in range(len(gaps)-t-63*d):
                block = sum(rows[t+8*d*a][i+d*b] << (8*a+b)
                            for a in range(8) for b in range(8))
                flat = sum(rows[t][i+d*j] << j for j in range(64))
                assert pascal8(block) == flat and pascal8(flat) == block
                insert(pivots, (1 << 64) | block)
                insert(line_pivots, (1 << 46) | scan(block))
                if len(pivots) == 65:
                    counts.append(i+1)
                    break
            assert (len(pivots), len(line_pivots)) == (65, 40)
        print("t", t, "first full board span, strides 1 to 64 by doubling", counts)


def units_and_knights():
    for x in range(256):
        board = sum(((x >> ((j-i) % 8)) & 1) << (8*i+j)
                    for i in range(8) for j in range(8))
        assert scan(board) == line_reading(x, 8)
        if x.bit_count() % 2:
            assert len({mul(x, y) for y in range(256)}) == 256
    edges, useful = 0, 0
    for i in range(64):
        a, b = divmod(i, 8)
        for j in range(i+1, 64):
            c, d = divmod(j, 8)
            if (a-c)**2+(b-d)**2 == 5:
                s, t = (b-a) % 8, (d-c) % 8
                assert abs(s-t) % 2
                edges += 1
                useful += ((68 >> s) ^ (68 >> t)) & 1
    print("all knight edges, useful for circulant completion", edges, useful)


if __name__ == "__main__":
    marks()
    lift_tests()
    primes = odd_primes(100000)
    half = [(y-x)//2 for x, y in zip(primes, primes[1:])]
    print(len(primes), "odd primes ending with", primes[-1])
    chart_examples(primes, half)
    boards(half)
    mesh_ranks()
    units_and_knights()
