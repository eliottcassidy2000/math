"""Exact orientation counts on the two smallest Moore graphs and degree-57 bounds."""
from collections import Counter
from fractions import Fraction
from math import factorial, log10


def cycle_edges(n):
    return {tuple(sorted((i, (i + 1) % n))) for i in range(n)}


def orientation_census(n, edges):
    """Enumerate directed spanning words on the support, then all free orientations."""
    edges = sorted(edges)
    neighbors = [[] for _ in range(n)]
    for j, (u, v) in enumerate(edges):
        neighbors[u].append((v, j, 1))
        neighbors[v].append((u, j, 0))
    heights = [0] * (1 << len(edges))
    full_vertices = (1 << n) - 1
    full_edges = (1 << len(edges)) - 1
    ordered_words = 0

    def extend(last, seen, used, direction):
        nonlocal ordered_words
        if seen == full_vertices:
            ordered_words += 1
            free = full_edges ^ used
            add = free
            while True:
                heights[direction | add] += 1
                if add == 0:
                    return
                add = (add - 1) & free
        for v, index, bit in neighbors[last]:
            if not (seen >> v) & 1:
                extend(v, seen | (1 << v), used | (1 << index), direction | (bit << index))

    for start in range(n):
        extend(start, 1 << start, 0, 0)
    assert sum(heights) == ordered_words * (1 << (len(edges) - n + 1))
    return ordered_words // 2, Counter(heights)


def star_word_bounds(m):
    """Guaranteed counts of length m or m-1 words ending in one permutation cycle."""
    last = [int(c == 1) for c in range(m + 2)]
    for t in range(1, m + 1):
        current = [0] * (m + 2)
        current[1] = (m - 1) * last[2]
        for c in range(2, m + 1):
            current[c] = min((m - 1) * last[c - 1],
                             (c - 1) * last[c - 1] + (m - c) * last[c + 1])
        if t == m - 1:
            even, at_even = min((current[c], c) for c in range(2, m + 1, 2))
        last = current
    odd, at_odd = min((last[c], c) for c in range(1, m, 2))
    return ((m - 2) * even, at_even), (odd, at_odd)


def check_upper_bound():
    """Use rational enclosures to verify balancing and the claimed decimal upper bound."""
    n = 3250
    # floor(10^6 (r!)^(1/r)), found by exact integer powers.
    scale = 10**6
    lower = [0]
    for r in range(1, 58):
        target = factorial(r) * scale**r
        left, right = 0, (r + 1) * scale
        while right - left > 1:
            mid = (left + right) // 2
            if mid**r <= target:
                left = mid
            else:
                right = mid
        lower.append(left)
    assert all(2*lower[r] >= lower[r-1] + lower[r+1] + 2 for r in range(1, 57))
    # Exact integer comparison with a safe bound on f(n) via f(n) <= n.
    hi28, hi29 = (Fraction(lower[r] + 1, scale) for r in (28, 29))
    safe = 1625*n*(hi28*hi29)**1624*(hi28+hi29)
    assert safe < 2*10**3451
    # Stirling is unnecessary for the final decimal claim. Compare U itself after
    # replacing f(n) by the rational 1200, certified by 3250! < 1200^3250.
    assert factorial(n) < 1200**n
    upper = safe * Fraction(1200, n)
    assert upper < 55*10**3449
    print("degree-57 oriented upper bound log10", log10(upper.numerator)-log10(upper.denominator))


if __name__ == "__main__":
    petersen = cycle_edges(5) | {(i, i+5) for i in range(5)}
    petersen |= {tuple(sorted((5+i, 5+(i+2) % 5))) for i in range(5)}
    for n, graph in ((5, cycle_edges(5)), (10, petersen)):
        words, heights = orientation_census(n, graph)
        print(n, "unoriented spanning paths", words, "height:count", sorted(heights.items()))

    (even, ce), (odd, co) = star_word_bounds(56)
    assert even == 54*factorial(55)
    a = Fraction(14, 55)
    even_yield = Fraction(56, 8)*a**55  # one pair across the two circuits, in either order
    odd_yield = Fraction(57, 2)*a**56  # put the root at the required end
    lower = Fraction(factorial(56), 2**57) * min(even*even_yield, odd*odd_yield)
    assert lower > 491*10**98 and odd > 675*10**73
    print("even/odd worst states:", ce, co, "; orientation lower bound:", -(-lower.numerator//lower.denominator))
    print("decimal log10 of lower bound", log10(lower))
    check_upper_bound()
