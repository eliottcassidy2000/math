"""Replay the fixed-target component and mirror-tower claims in OPERATIONS.md."""

from collections import Counter
from math import gcd, isqrt


def components(target):
    graph = {x: [] for x in range(1, target)}

    def add_edge(x, y, color):
        graph[x].append((y, color))
        graph[y].append((x, color))

    for x in graph:
        y = target - x
        if x < y:
            add_edge(x, y, "A")
        if x > 1 and target % x == 0 and x < target // x:
            add_edge(x, target // x, "B")

    seen = set()
    paths = Counter()
    for start in graph:
        if start in seen or len(graph[start]) > 1:
            continue
        word = ""
        previous, x = None, start
        while True:
            assert x not in seen
            seen.add(x)
            rest = [(y, op) for y, op in graph[x] if y != previous]
            if not rest:
                break
            assert len(rest) == 1
            y, op = rest[0]
            word += op
            previous, x = x, y
        paths[min(word, word[::-1])] += 1
    assert seen == set(graph), f"unvisited cycle at target {target}"
    return paths


def check_components():
    starts = [{}, {"": 1}, {"A": 1}, {"A": 1, "": 1}]
    for target, counts in enumerate(starts, start=1):
        assert components(target) == Counter(counts)
    for target in range(5, 1025):
        divisors = sum(target % d == 0 for d in range(1, target + 1))
        pairs = (divisors - 2 - (isqrt(target) ** 2 == target)) // 2
        half = int(target % 2 == 0)
        sums = (target - 1) // 2
        counts = {"ABA": pairs - half, "AB": half, "A": sums - 2 * pairs + half}
        assert components(target) == Counter({w: n for w, n in counts.items() if n})


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h


def primitive(matrix):
    factor = gcd(*matrix)
    if next(x for x in matrix if x) < 0:
        factor = -factor
    return tuple(x // factor for x in matrix)


def sum_mirror(n):
    return -1, n, 0, 1


def product_of_mirrors(n):
    return n, -n, 1, 0


def check_parent_transport(n, k, target, slope, shift):
    def image(x):
        return slope * x + shift

    assert image(1) <= 0 < image(2)
    assert image(n - 2) < target <= image(n - 1)
    for x in range(2, n - 1):
        y = image(x)
        assert y % slope == shift % slope
        assert target - y == image(n - x)
        if n % x == 0:
            product = y * image(n // x)
            assert 2 * product >= image(2) * target
            assert product >= 2 * target
            assert (product == 2 * target) == (n == 6 and k == 2 and x in (2, 3))


def check_towers():
    identity = (1, 0, 0, 1)
    for n, order in [(1, 3), (2, 4), (3, 6)]:
        power = identity
        for k in range(1, order + 1):
            power = primitive(multiply(power, product_of_mirrors(n)))
            assert (power == identity) == (k == order)

    for n in range(5, 129):
        levels, u = [4, n], [0, 1]
        for k in range(2, 17):
            levels.append(2 + (n - 2) * (levels[-1] - 2) - (levels[-2] - 2))
            u.append((n - 2) * u[-1] - u[-2])
        power = identity
        for k in range(1, 17):
            power = primitive(multiply(power, product_of_mirrors(n)))
            target = levels[k]
            assert (target - n * u[k]) % 2 == 0
            affine = (u[k], (target - n * u[k]) // 2, 0, 1)
            assert primitive(multiply(affine, power)) == primitive(
                multiply(product_of_mirrors(target), affine)
            )
            assert primitive(multiply(affine, sum_mirror(n))) == primitive(
                multiply(sum_mirror(target), affine)
            )
            j = k // 2
            predicted = n * (u[j + 1] - u[j]) ** 2 if k % 2 else (levels[j] - 2) ** 2
            assert target == predicted
            if k >= 2:
                check_parent_transport(n, k, target, u[k], affine[1])
        if n == 5:
            assert levels[1:7] == [5, 9, 20, 49, 125, 324]


if __name__ == "__main__":
    check_components()
    check_towers()
    print("Colored components agree for N=1..1024.")
    print("Elliptic orders 3, 4, 6 and all 1,984 conjugacy pairs and square identities agree.")
    print("The summand transport and the sharp factor-product lower bound agree.")
