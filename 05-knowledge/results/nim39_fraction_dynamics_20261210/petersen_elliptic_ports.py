"""Check linear lifts of the three-cycle on elliptic 2-torsion ports."""
from collections import Counter
from math import inf


def valuation(x):
    return (abs(x) & -abs(x)).bit_length()-1 if x else inf


def cycle_counts(k, matrix):
    modulus = 2**k
    def normalize(x, y):
        if x % 2:
            return 1, (y*pow(x, -1, modulus)) % modulus
        return (x*pow(y, -1, modulus)) % modulus, 1

    todo = {(1, y) for y in range(modulus)} | {(x, 1) for x in range(0, modulus, 2)}
    counts = Counter()
    a, b, c, d = matrix
    while todo:
        start = next(iter(todo))
        point = start
        length = 0
        while point in todo:
            todo.remove(point)
            x, y = point
            point = normalize(a*x+b*y, c*x+d*y)
            length += 1
        assert point == start
        counts[length] += 1
    return counts


def check(k, matrix):
    x, y, z, w = matrix
    t, d = x+w, x*w-y*z
    a, b = valuation(t*t-d), valuation(t*t-3*d)
    if k <= a:
        length = 3
    elif k <= a+b:
        length = 6
    else:
        length = 6*2**(k-a-b)
    counts = cycle_counts(k, matrix)
    assert counts == {length: 3*2**(k-1)//length}
    return sum(counts.values())


if __name__ == "__main__":
    for t in range(-7, 8, 2):
        for d in range(-7, 8, 2):
            for k in range(1, 9):
                check(k, (0, -d, 1, t))
    for k in range(1, 11):
        assert check(k, (1, 1, 1, 0)) == (1 if k <= 2 else 2)
        assert check(k, (2, 1, 1, 1)) == min(2**(k-1), 4)
    for a, b, t, orbits in ((0, 10, 1, 4), (2, 10, 3, 8), (1, 5, 5, 16), (0, 2, 7, 4)):
        assert (4*a**3 + 27*b*b) % 19
        size = 1 + sum((y*y-x**3-a*x-b) % 19 == 0 for x in range(19) for y in range(19))
        assert 20-size == t and check(8, (0, -19, 1, t)) == orbits
    print("Projective periods checked on 512 matrix/level cases; both sharp families through level 10.")
