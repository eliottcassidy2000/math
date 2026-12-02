"""Exact controls for TABLES.md. Uses only the Python standard library."""
from collections import Counter
from itertools import product
from math import gcd, isqrt


def determinant(rows):
    """Fraction-free elimination, including singular test matrices."""
    a = [row[:] for row in rows]
    sign = previous = 1
    for k in range(len(a) - 1):
        pivot_row = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, len(a)):
            factor = a[i][k]
            for j in range(k + 1, len(a)):
                a[i][j] = (pivot * a[i][j] - factor * a[k][j]) // previous
        previous = pivot
    return sign * a[-1][-1]


def score(value, modulus):
    residue = value % modulus
    return 0 if residue == 0 else (-1 if residue % 2 else 1)


def detector_controls():
    for n in range(2, 102):
        parity = lambda value: (value % n) % 2
        if n % 2 == 0:
            assert all(parity(a * (3*x-1)) == parity(a * (3*x+1))
                       for x in range(n) for a in range(n))
            continue
        h = pow(2, -1, n)
        for a, miss in ((h, n - 1), (-h, 1)):
            assert [z for z in range(n) if parity(a * (z-1)) == parity(a * (z+1))] == [miss]
        fixed = [a for a in range(n) if all(
            parity(a * (3*x-1)) != parity(a * (3*x+1)) for x in range(n))]
        assert bool(fixed) == (n % 3 == 0)
    for s in range(1, 13):
        n = (1 << s) + 1
        for y in range(1, n):
            code = 0
            for j in range(1, s + 1):
                code = 2 * code + ((y * (1 << j)) % n) % 2
            assert code == y - 1
        distances = Counter()
        for z in range(n):
            if z not in (1, n-1):
                low = (z - 1) % n - 1
                high = (z + 1) % n - 1
                distances[(low ^ high).bit_count()] += 1
        assert distances == {j: (1 if j == s else 1 << (s-j)) for j in range(1, s+1)}
    print("All row observers through modulus 101; complete dyadic cubes through s=12.")


def reconstruction_controls():
    for n in range(3, 62, 2):
        rows = range(1, (n+1)//2)
        table = [[score(a * y, n) for y in rows] for a in rows]
        table_det = abs(determinant(table))
        assert table_det
        for delta in (1, 2, 3, 5):
            remaining = set(range(n))
            components = 0
            while remaining:
                pending = [remaining.pop()]
                components += 1
                while pending:
                    x = pending.pop()
                    for neighbour in ((-x) % n, (-2 * delta - x) % n):
                        if neighbour in remaining:
                            remaining.remove(neighbour)
                            pending.append(neighbour)
            assert components == (1 + gcd(n, delta)) // 2
        if n <= 39:
            matrix = [[score(a*(z+c), n) for z in range(n)]
                      for c in (-1, 1) for a in rows] + [[1] * n]
            assert abs(determinant(matrix)) == n * table_det**2
            if n % 3 == 0:
                # A recovered odd-part column has a distinguished output in 1 mod 3.
                plus_support = {(z+1) % n for z in range(0, n, 3)}
                assert plus_support.isdisjoint({-z % n for z in plus_support})
    print("Full odd-row rank through 61; two-sign reconstruction matrices through 39.")


def signed_shift_matrix(word):
    m = len(word)
    extended = word + [-x for x in word]
    return [extended[i:i+m] for i in range(m)]


def fermat_controls():
    for m in (1, 2, 4, 8):
        for word in product((-1, 1), repeat=m):
            d = abs(determinant(signed_shift_matrix(list(word))))
            assert d % (1 << m) == 1 << (m-1)
    for p in range(7, 102, 2):
        if any(p % r == 0 for r in range(2, isqrt(p)+1)):
            continue
        period = (p-1) & -(p-1)
        if period == p-1:
            continue
        word = [1 if i % period < period // 2 else -1 for i in range((p-1)//2)]
        assert determinant(signed_shift_matrix(word)) == 0
    # Known h^-_p for the small primes displayed in the note.
    for p, h_minus in ((3, 1), (5, 1), (7, 1), (11, 1), (13, 1), (17, 1), (23, 3)):
        m = (p-1)//2
        h = next(k for k in range(1, p) if pow(2, k, p) == 1)
        factor = ((2**h-1)**(m//h) if h % 2 else (2**(h//2)+1)**(2*m//h))
        matrix = [[score(a*y, p) for y in range(1, m+1)] for a in range(1, m+1)]
        d = abs(determinant(matrix))
        assert d * p == (1 << (m-1)) * h_minus * factor
        print(f"p={p:2}  |parity determinant|={d}")


if __name__ == "__main__":
    detector_controls()
    reconstruction_controls()
    fermat_controls()
