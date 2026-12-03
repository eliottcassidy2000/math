"""Exact checks for colored cancellation and Fibonacci-diagonal simplex layers."""
from collections import Counter
from itertools import combinations, product
from math import isqrt


def stripe(depth):
    left, right = "U", "UV"
    for _ in range(depth):
        left, right = right, right + left
    return left.replace("U", "CA").replace("V", "B")


def survivors(word):
    """Sum legal subsets by their separately marked A positions, retaining signs."""
    counts = Counter()

    def visit(i, marked, sign):
        if i >= len(word):
            counts[marked] += sign
            return
        visit(i + 1, marked, sign)
        if word[i] == "A":
            visit(i + 2, marked + (i,), sign)
        if word[i] == "C":
            visit(i + 2, marked, -sign)

    visit(0, (), 1)
    return {sites: total for sites, total in counts.items() if total}


def check_colored_runs():
    word = stripe(18)
    assert set(word.split("B")[1:-1]) == {"CA", "CACA"}
    for number in range(1, 5):
        for sizes in product((1, 2), repeat=number):
            fragment = "B".join("CA" * size for size in sizes)
            mandatory, optional = [], []
            pos = 0
            for size in sizes:
                mandatory.append(pos + 1)
                if size == 2:
                    optional.append(pos + 3)
                pos += 2 * size + 1
            expected = {
                tuple(sorted(mandatory + list(extra))): 1
                for k in range(len(optional) + 1)
                for extra in combinations(optional, k)
            }
            assert survivors(fragment) == expected


def check_quadratic_term():
    word = stripe(10)
    weights = {"A": 2, "B": 5, "C": 3}
    # Constant, linear and quadratic coefficients at activities t*weight.
    free = blocked = prior = (1, 0, 0)
    forbidden = 0
    last = 0
    fib, fib_next = 1, 1
    free_total = blocked_total = prior_total = 1
    for length, letter in enumerate(word, start=1):
        w = weights[letter]
        free = (1, free[1] + w, free[2] + w * free[1])
        prior, blocked = blocked, (1, blocked[1] + w, blocked[2] + w * prior[1])
        forbidden += w * last
        last = w
        assert free[1] == blocked[1] and free[2] - blocked[2] == forbidden
        free_total *= 2
        prior_total, blocked_total = blocked_total, blocked_total + prior_total
        fib, fib_next = fib_next, fib + fib_next
        assert free_total == 2**length and blocked_total == fib_next


def check_modes():
    a, b = 0, 1
    expected = set()
    for index in range(35):
        if index and index % 4 == 0:
            expected.add(a - 1)
        a, b = b, a + b
    for n in range(2, 1001):
        layer = [1]
        for j in range(n // 2):
            numerator = (n - 2 * j) * (n - 2 * j - 1)
            denominator = (j + 1) * (n - j)
            q, rem = divmod(layer[-1] * numerator, denominator)
            assert rem == 0
            layer.append(q)
        maximum = max(layer)
        actual = [j for j, value in enumerate(layer) if value == maximum]
        root_floor = isqrt(5 * (n + 1)**2 + 4)
        mode = (5*n - 3 - root_floor + 9) // 10
        predicted = [mode, mode + 1] if n in expected else [mode]
        assert actual == predicted
    observed = set()
    for n in range(2, 100_001):
        disc = 5*(n + 1)**2 + 4
        root = isqrt(disc)
        if root * root == disc and (5*n - 3 - root) % 10 == 0:
            observed.add(n)
    assert observed == {n for n in expected if n <= 100_000}
    print("Two modal layers through width 100000:", sorted(observed))


if __name__ == "__main__":
    check_colored_runs()
    check_quadratic_term()
    check_modes()
    print("All marked cancellations through four runs and quadratic coefficients verified.")
