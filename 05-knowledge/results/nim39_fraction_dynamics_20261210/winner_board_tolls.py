"""Finite checks for the two-rail counterfeit. All heights are half-gaps."""
from itertools import product
from math import gcd

from gilbreath_nested_staircases import odd_primes
from half_prime_triangles import insert, scan


def diff(row):
    return [abs(x-y) for x, y in zip(row, row[1:])]


def ancestor(bits):
    """Row-two root of the unique odd path when the binary apex is 1."""
    rows = [diff(diff(bits))]
    while len(rows[-1]) > 1:
        rows.append(diff(rows[-1]))
    if rows[-1][0] == 0:
        return None
    j = 0
    for row in reversed(rows[:-1]):
        j += 1-row[j]
    return j


def bridge_seed(w):
    """One minus a simultaneous nonsquare for odd squarefree w."""
    primes = [p for p in odd_primes(w) if w % p == 0]
    return next(s for s in range(w)
                if all(pow((1-s) % p, (p-1)//2, p) == p-1 for p in primes))


def lift(bits, j, left, right, w, H):
    """left and right designate the parity of high slots on each flank."""
    n = len(bits)
    assert H >= 16*w*w and 0 <= j <= n-3
    assert w >= 3 and w % 2
    g = [None]*n
    c = diff(bits)
    d = [w+1+w*z for z in c]
    residue = (-pow(2, -1, w)) % w
    s = bridge_seed(w)
    if left == right:
        B = next(i for i in range(2*w, 4*w) if i % 2 == 0 and i % w == residue)
        for i in range(j, j+3):
            g[i] = B + w*bits[i] + (w+1)*(i % 2 == left)
        lo, hi = j, j+2
    else:
        m = j - (j % 2 == left)
        h = m+w+1
        assert m >= 1 and h+1 < n
        g[m] = next(i for i in range(4*w, 6*w)
                    if i % 2 == bits[m] and i % w == residue)
        for i in range(m, h):
            g[i+1] = g[i]+d[i]
        g[m-1] = g[m]+d[m-1]
        g[h+1] = g[h]-d[h]
        lo, hi = m-1, h+1
    for direction, edge, high in [(-1, lo, left), (1, hi, right)]:
        for i in range(edge+direction, n if direction > 0 else -1, direction):
            u = i - 2*direction
            if i % 2 == high:
                movement = abs(bits[i]-bits[u]) * (1 if g[u] < H else -1)
            else:
                movement = bits[i]-bits[u]
            g[i] = g[u]+w*movement
    return g, (s-1 if left == 0 else s) % w


def check(bits, j, left, right, w, H):
    g, label = lift(bits, j, left, right, w, H)
    assert gcd(label, w) == 1
    for u in g:
        assert 0 < u <= H+w
        if left == right:
            assert gcd(u, w) == 1
        label += 2*u
        assert gcd(label, w) == 1
    assert [u % 2 for u in g] == list(bits)
    assert all(y % w == 1 for y in diff(g))
    assert diff(diff(g)) == [w*u for u in diff(diff(bits))]
    assert max(g[j:j+3]) <= 14*w
    return g


def path_ledger(g):
    rows = [g]
    while len(rows[-1]) > 1:
        rows.append(diff(rows[-1]))
    j, tolls = 0, []
    for row in reversed(rows[:-1]):
        assert row[j] != row[j+1]
        tolls.append(min(row[j:j+2]))
        j += row[j+1] > row[j]
    return rows[-1][0], j, tolls[::-1]


def sampled(g):
    rows = [g]
    for _ in range(56):
        rows.append(diff(rows[-1]))
    return [sum((rows[8*a][i+u] & 1) << (8*a+u)
                for a in range(8) for u in range(8))
            for i in range(len(g)-63)]


def replay():
    counts = [0, 0]
    for n in range(3, 11):
        for bits in product(range(2), repeat=n):
            j = ancestor(bits)
            if j is None:
                continue
            for left, right in product(range(2), repeat=2):
                m = j - (j % 2 == left)
                if left != right and (m < 1 or m+5 >= n):
                    continue
                g = check(bits, j, left, right, 3, 144)
                apex, origin, toll = path_ledger(g)
                assert apex == 3 and all(toll[:2]) and not any(toll[2:])
                assert g[origin] == apex + sum(toll)
                counts[left != right] += 1
    print("odd binary apices, lifts with unchanged and reversed high side", counts)
    p = odd_primes(100000)
    b = [(y-x)//2 % 2 for x, y in zip(p, p[1:])]
    real = [(y-x)//2 for x, y in zip(p, p[1:])][1200:1602]
    a, source, paid = path_ledger(real)
    assert (a, source, real[source], gcd(*diff(diff(real)))) == (1, 179, 10, 1)
    boards, board_rank, line_rank = sampled(real), {}, {}
    for board in boards:
        insert(board_rank, board | 1 << 64)
        insert(line_rank, scan(board) | 1 << 46)
    assert (len(board_rank), len(line_rank)) == (65, 40)
    print("real apex, source, paid steps", a, source,
          [(i+1, v) for i, v in enumerate(paid) if v])
    print("affine dimensions", len(board_rank)-1, len(line_rank)-1)
    for w in (3, 15, 105):
        for x in range(1200, 3600):
            t = x//3+1
            bits = b[x:x+t+1]
            j = ancestor(bits)
            if j is None or min(j, t-j) <= w+4:
                continue
            g = check(bits, j, 1, 0, w, 16*w*w)
            assert x == 1200 and t == 401 and sampled(g) == boards
            apex, origin, toll = path_ledger(g)
            assert apex == w and all(toll[:2]) and not any(toll[2:])
            assert gcd(*g) == gcd(*diff(g)) == 1 and gcd(*diff(diff(g))) == w
            print("wheel, x, t, row-two root, source, first tolls, apex",
                  w, x, t, j, origin, toll[:2], apex)
            break
        else:
            raise AssertionError("no marked block")
    # Exercise saturated ramps on a long strip with repeated rail changes.
    for left, right in product(range(2), repeat=2):
        g = check(b[:8000], 4000, left, right, 15, 3600)
        for start, high in [(0, left), (7998, right)]:
            assert abs(g[start+high]-3600) <= 15
            assert g[start+1-high] < 16*15**2
    print("both rails checked in all four orientations on 8000 bits")


if __name__ == "__main__":
    replay()
