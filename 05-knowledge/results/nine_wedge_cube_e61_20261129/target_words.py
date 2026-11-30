"""All fixed-root continuations of the 120 increasing pentagon squares and their edges."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product


@lru_cache(None)
def registers(rows):
    """Return (height, end, split, deletion) at each root by endpoint subset DP."""
    n = len(rows)
    full = (1 << n) - 1
    end = [[0] * n for _ in range(full + 1)]
    start = [[0] * n for _ in range(full + 1)]
    total = [1] + [0] * full
    for mask in range(1, full + 1):
        for i in range(n):
            if not mask >> i & 1:
                continue
            rest = mask ^ (1 << i)
            end[mask][i] = sum(end[rest][j] for j in range(n) if rows[j] >> i & 1) if rest else 1
            start[mask][i] = sum(start[rest][j] for j in range(n) if rows[i] >> j & 1) if rest else 1
        total[mask] = sum(end[mask])
    return tuple((total[full], end[full][i], sum(start[m][i] * total[full ^ m]
                  for m in range(1, full + 1)), total[full ^ (1 << i)]) for i in range(n))


def pentagon(word):
    rows = [0] * 5
    for j in range(10):
        a, b = j % 5, (j % 5 + 1 + j // 5) % 5
        if word >> j & 1:
            a, b = b, a
        rows[a] |= 1 << b
    return tuple(rows)


def squares():
    states = [registers(pentagon(word)) for word in range(1024)]
    for word, start in enumerate(states):
        signature = (word & 31) ^ (word >> 5)
        for a, b in combinations([i for i in range(5) if not signature >> i & 1], 2):
            for i, j in product((a, a + 5), (b, b + 5)):
                corner = [states[w] for w in (word, word ^ 1 << i, word ^ 1 << j, word ^ 1 << i ^ 1 << j)]
                if [r[0][0] - start[0][0] for r in corner] == [0, 2, 2, 4]:
                    yield word, (i, j), corner


def height(state, x):
    h, e, u, g = state
    while x:
        bit = x & 1
        h, e, u = h + bit * (u - e), bit * g, 2 * u - bit * g
        x >>= 1
    return h


def reverse(r, n):
    return int(format(r, f"0{n}b")[::-1], 2)


def differences(left, right):
    return tuple(r - l for l, r in zip(left, right))


def nonzero_word_bound(a, b):
    """If positive, absolute gain-register contribution is at least bound times x."""
    lower, upper = sorted((a, a - b))
    return max(0, lower, -upper)


def ray_membership(ray, h):
    a, b = ray
    if not b:
        return a == h
    if (h - a) % b:
        return False
    q = (h - a) // b
    return q > 0 and q & (q - 1) == 0


def summarize(finite, rays):
    values = set(finite) | {a for a, b in rays if b == 0}
    infinite = {(a, b) for a, b in rays if b > 0}
    def covered(h):
        return h in values or any(ray_membership(ray, h) for ray in infinite)
    heads = set()
    for a, b in infinite:
        while b % 2 == 0 and covered(a + b // 2):
            b //= 2
        heads.add((a, b))
    return sorted(h for h in values if not any(ray_membership(ray, h) for ray in heads)), sorted(heads)


def solve_differences(states, wanted):
    """Exact lower-corner outputs at any word length, for a fixed dyadic slope."""
    seed = states[0]
    constraints = [(differences(seed, other), d) for other, d in zip(states[1:], wanted)]
    finite, rays = set(), set()

    def mismatch(x):
        return tuple(height(diff, x) - d for diff, d in constraints)

    def test(x):
        if not any(mismatch(x)):
            finite.add(min(height(state, x) for state in states))

    test(0)
    for (h, e, a, b), d in constraints:
        for (hh, ee, aa, bb), dd in constraints:
            det = a * bb - b * aa
            if not det:
                continue
            for p in (0, 1):
                x = Fraction((d - h + e * p) * bb - (dd - hh + ee * p) * b, det)
                if x >= 0 and x.denominator == 1 and x.numerator % 2 == p:
                    test(x.numerator)
            return finite, rays
    for (h, e, a, b), d in constraints:
        bound = nonzero_word_bound(a, b)
        if bound:
            for x in range(1, (abs(d - h) + abs(e)) // bound + 1):
                test(x)
            return finite, rays
    for (h, e, a, b), d in constraints:
        if b:
            break
    else:
        raise ValueError("flat pair or cube requires a different inverse")
    slope = Fraction(a, b)
    if slope.denominator & (slope.denominator - 1):
        raise ValueError("slope is not dyadic")
    s = slope.denominator.bit_length() - 1
    c = Fraction(abs(e) + abs(d - h), abs(b))
    limit = 2
    while limit <= 2 * c + Fraction(3, 2) * (s + 2 + limit.bit_length()):
        limit *= 2
    low_bits = (limit - 1).bit_length()
    width = s + low_bits + 1
    for x in range(1, 1 << (width - 1)):
        test(x)

    for t in range(1 - limit, limit):
        def address(n):
            r = slope.numerator * (1 << (n - s)) + t
            return reverse(r, n) if 0 <= r < 1 << n and r & 1 else None
        x0, x1 = address(width), address(width + 1)
        if x0 is None:
            assert x1 is None
            continue
        assert x1 is not None
        m0, m1 = mismatch(x0), mismatch(x1)
        left = tuple(2 * u - v for u, v in zip(m0, m1))
        right = tuple(v - u for u, v in zip(m0, m1))
        if any(right):
            j = next(i for i, v in enumerate(right) if v)
            q = Fraction(-left[j], right[j])
            if q > 0 and q.denominator == 1 and q.numerator & (q.numerator - 1) == 0:
                test(address(width + q.numerator.bit_length() - 1))
        elif not any(left):
            y0 = min(height(state, x0) for state in states)
            y1 = min(height(state, x1) for state in states)
            rays.add((2 * y0 - y1, y1 - y0))
    return finite, rays


def run():
    square_results, edge_results = Counter(), {1: Counter(), -1: Counter()}
    edge_lists = {1: [set(), set()], -1: [set(), set()]}
    square_lists = [set(), set()]
    for _, _, corner in squares():
        for root in range(5):
            states = tuple(r[root] for r in corner)
            square_results[states] += 1
            for i, j in ((0, 1), (0, 2), (1, 3), (2, 3)):
                for sign in (1, -1):
                    edge_results[sign][(states[i], states[j])] += 1
    for states in square_results:
        finite, rays = solve_differences(states, (2, 2, 4))
        square_lists[0].update(finite)
        square_lists[1].update(rays)
    print("rooted squares:", sum(square_results.values()), summarize(*square_lists))
    for sign, cases in edge_results.items():
        for states in cases:
            finite, rays = solve_differences(states, (2 * sign,))
            edge_lists[sign][0].update(finite)
            edge_lists[sign][1].update(rays)
        finite, rays = summarize(*edge_lists[sign])
        print("signed direction", sign, sum(cases.values()), "| finite lower counts:", finite, "| rays:", rays)
        target = 2**60 * (2**61 - 1) - 1
        assert target not in finite and not any(ray_membership(ray, target) for ray in rays)
    assert summarize(*square_lists) == ([1, 11], [])


if __name__ == "__main__":
    run()
