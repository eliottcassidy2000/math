"""Exact checks for the two-flip register, its Schubert ranks and its censuses."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb

PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
PROGRAM = ((17, 91), (78, 85), (19, 51), (23, 38), (29, 33), (77, 29),
           (95, 23), (77, 19), (1, 17), (11, 13), (13, 11), (15, 2),
           (1, 7), (55, 1))


def orient(rows, winner, loser):
    rows[winner] |= 1 << loser
    rows[loser] &= ~(1 << winner)


def transitive(n):
    return [(1 << n) - (1 << (v + 1)) for v in range(n)]


def join(left, right):
    cut = ((1 << len(right)) - 1) << len(left)
    return [row | cut for row in left] + [row << len(left) for row in right]


def degrees(rows):
    return [r.bit_count() for r in rows]


def triangles(rows):
    return sum(((rows[a] >> b) & 1) == ((rows[b] >> c) & 1) ==
               ((rows[c] >> a) & 1) for a, b, c in combinations(range(len(rows)), 3))


def score(ds):
    return sum(comb(d + 2, 3) for d in ds)


def hamilton(rows):
    @lru_cache(None)
    def suffix(v, remaining):
        if not remaining:
            return 1
        possible = rows[v] & remaining
        total = 0
        while possible:
            bit = possible & -possible
            possible ^= bit
            total += suffix(bit.bit_length() - 1, remaining ^ bit)
        return total
    full = (1 << len(rows)) - 1
    return sum(suffix(v, full ^ (1 << v)) for v in range(len(rows)))


def check_large_tile():
    rows = transitive(14)
    for i in range(4):
        for j in range(4, 14):
            orient(rows, j, i)
    arcs = [(1, 4), (4, 0), (2, 5), (5, 3)]
    for a, b in arcs:
        orient(rows, a, b)
    for i, d in enumerate((4, 6, 6, 6)):
        needed = d - rows[i].bit_count()
        for j in range(6, 6 + needed):
            orient(rows, i, j)
    endpoint = rows.copy()
    for a, b in arcs:
        orient(endpoint, b, a)
    assert (score(degrees(rows)[:4]), score(degrees(endpoint)[:4])) == (188, 189)
    assert triangles(rows) == triangles(endpoint) == 79
    assert (hamilton(rows), hamilton(endpoint)) == (3128821, 3724215)
    return rows, endpoint


CYCLE = [2, 4, 1]
SINGLE = [0]
ZERO = join(CYCLE, SINGLE)
ONE = ZERO.copy()
# In the directed triangle 0->1->2->0 reverse 0->sink and 1->2.
for u, v in ((0, 3), (1, 2)):
    orient(ONE, v, u)


def check_small_tile():
    assert sorted(degrees(ZERO)) == [0, 2, 2, 2]
    assert sorted(degrees(ONE)) == [1, 1, 1, 3]
    assert hamilton(ZERO) == hamilton(ONE) == 3
    assert triangles(ZERO) == triangles(ONE) == 1
    assert score(degrees(ONE)) - score(degrees(ZERO)) == 1
    for a, b, expected_tri in ((0, 3, 2), (1, 2, 0)):
        mid = ZERO.copy()
        orient(mid, b, a)
        assert triangles(mid) == expected_tri


def check_rectangles():
    for k, ell in product(range(1, 5), range(1, 7)):
        n = 3*k + ell
        base = comb(n+2, 4) - k*(ell+2) - 3*comb(k, 2)
        histogram = Counter()
        signatures = set()
        for marked in combinations(range(k+ell), k):
            board = []
            for pos in range(k+ell):
                board = join(board, CYCLE if pos in marked else SINGLE)
            rank = sum(pos-j for j, pos in enumerate(marked))
            ds = degrees(board)
            assert score(ds) == base + rank
            assert triangles(board) == k
            signatures.add(tuple(sorted(ds)))
            histogram[rank] += 1
        assert len(signatures) == comb(k+ell, k)
        assert sorted(histogram) == list(range(k*ell + 1))
        # The q=2 point count follows independently by counting ordered bases.
        weighted = sum(count * 2**rank for rank, count in histogram.items())
        num = den = 1
        for j in range(k):
            num *= 2**(k+ell) - 2**j
            den *= 2**k - 2**j
        assert weighted*den == num


def degree_poly_at_two(bits):
    base = sum(2**d for d in degrees(ZERO))
    return sum((base + b) << (4*j) for j, b in enumerate(bits))


def decode_bits(census, m):
    value = census - degree_poly_at_two([0]*m)
    bits = [(value >> (4*j)) & 15 for j in range(m)]
    assert set(bits) <= {0, 1} and value >> (4*m) == 0
    return bits


def gray_decode(word):
    exponent = 0
    while word:
        exponent ^= word
        word >>= 1
    return exponent


def encode_integer(n, width):
    bits = []
    for p in PRIMES:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        assert e < 1 << width
        g = e ^ (e >> 1)
        bits.extend((g >> t) & 1 for t in range(width))
    assert n == 1
    return bits


def check_primegame(steps=3000, width=5):
    n = 2
    outputs = []
    max_bits = 0
    for step in range(steps):
        bits = encode_integer(n, width)
        seen = decode_bits(degree_poly_at_two(bits), len(bits))
        exps = [gray_decode(sum(b << t for t, b in enumerate(seen[j:j+width])))
                for j in range(0, len(seen), width)]
        if step and sum(exps[1:]) == 0:
            outputs.append(exps[0])
        for num, den in PROGRAM:
            if all(e or den % p for p, e in zip(PRIMES, exps)):
                break
        first = next((u, v) for u, v in PROGRAM if n % v == 0)
        assert (num, den) == first
        n = n // den * num
        next_bits = encode_integer(n, width)
        distance = sum(a != b for a, b in zip(bits, next_bits))
        assert distance == sum((num*den) % p == 0 for p in PRIMES)
        max_bits = max(distance, max_bits)
    assert max_bits == 5
    print(f"{steps} PRIMEGAME steps; exponents at pure powers of two {outputs}; maximum 10 flips.")


@lru_cache(None)
def canonical(n, rows):
    return min(sum(((rows[perm[a]] >> perm[b]) & 1) << j
                   for j, (a, b) in enumerate(combinations(range(n), 2)))
               for perm in permutations(range(n)))


def small_deck(rows, size):
    histogram = Counter()
    for s in combinations(range(len(rows)), size):
        induced = tuple(sum(((rows[v] >> w) & 1) << i for i, w in enumerate(s))
                        for v in s)
        histogram[canonical(size, induced)] += 1
    return histogram


def check_decks():
    left, right = ZERO, ONE
    for r in range(8):
        size = r + 4
        if r < 2:
            for h in range(1, size):
                assert small_deck(left, h) == small_deck(right, h)
            assert small_deck(left, size) != small_deck(right, size)
        for k in range(size):
            diff = sum(comb(d, k) for d in degrees(left)) - sum(comb(d, k) for d in degrees(right))
            if k == size-1:
                assert abs(diff) == 4**r * 2**comb(r, 2)
            else:
                assert diff == 0
        left, right = join(left, right), join(right, left)


if __name__ == "__main__":
    check_large_tile()
    check_small_tile()
    check_rectangles()
    check_primegame()
    check_decks()
    print("Both physical tiles, Gaussian ranks, degree decoding and deck depths passed.")
