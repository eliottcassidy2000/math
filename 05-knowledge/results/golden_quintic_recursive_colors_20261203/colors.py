"""Exact ABC-prefix recursion, its carries, and the five-state projective quotient."""
from functools import lru_cache
from itertools import permutations
from math import isqrt

RULE = {"A": "B", "B": "CA", "C": "CA"}
EMPTY = (0, 0, 0)
Q = ((1, 1), (1, 0))
IDENTITY = ((1, 0), (0, 1))


def add(left, right):
    return tuple(x + y for x, y in zip(left, right))


@lru_cache(None)
def tile_counts(letter, depth):
    if depth == 0:
        return tuple(int(letter == c) for c in "ABC")
    result = EMPTY
    for child in RULE[letter]:
        result = add(result, tile_counts(child, depth - 1))
    return result


def prefix_counts(n):
    if n < 0:
        raise ValueError("negative prefix length")
    depth = 0
    while sum(tile_counts("C", depth)) < n:
        depth += 1

    def visit(letter, level, requested):
        if requested == 0:
            return EMPTY
        counts = tile_counts(letter, level)
        if requested == sum(counts):
            return counts
        result = EMPTY
        for child in RULE[letter]:
            take = min(requested, sum(tile_counts(child, level - 1)))
            result = add(result, visit(child, level - 1, take))
            requested -= take
            if requested == 0:
                break
        return result

    return visit("C", depth, n)


def floor_alpha(n):
    return (3 * n - isqrt(5 * n * n) - 1) // 2 if n else 0


def beatty_counts(n):
    a, c = floor_alpha(n + 1), floor_alpha(n + 2)
    return a, n - a - c, c


def append_cell(indices, letter):
    if letter == "C":
        indices.append(2)
        return
    atom = 2 if letter == "A" else 3
    if not indices or indices[-1] != atom:
        raise ValueError("terminal atom inconsistent with incoming letter")
    while indices and indices[-1] == atom:
        indices.pop()
        atom += 2
    indices.append(atom - 1)


def projective_record(a, b):
    if a % 5 == 0 and b % 5 == 0:
        return "zero vector"
    denominator = (a - 3*b) % 5
    if not denominator:
        return "fixed"
    return 3*b*pow(denominator, -1, 5) % 5


def matmul(left, right):
    return tuple(tuple(sum(left[i][k]*right[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))


def matrix_power(n):
    if n == 0:
        return IDENTITY
    if n % 2:
        return matmul(matrix_power(n - 1), Q)
    half = matrix_power(n // 2)
    return matmul(half, half)


def trace(matrix):
    return matrix[0][0] + matrix[1][1]


def test():
    limit = 4096
    word = "C"
    while len(word) < limit:
        word = "".join(RULE[c] for c in word)
    fib = [0, 1]
    while fib[-1] <= 2*limit:
        fib.append(fib[-1]+fib[-2])
    prefix = EMPTY
    stack = []
    records = {}
    for n, c in enumerate(word[:limit], 1):
        prefix = add(prefix, tuple(int(c == x) for x in "ABC"))
        append_cell(stack, c)
        assert prefix == prefix_counts(n) == beatty_counts(n)
        assert sum(fib[i] for i in stack) == n
        assert all(i >= j+2 for i, j in zip(stack, stack[1:]))
        a, b, cc = prefix
        dangling = cc-a
        label = projective_record(a, b)
        assert dangling in (0, 1) and 2*a+b == n-dangling
        if label != "zero vector":
            assert (label == 2) == ((n-dangling)%5 == 0)
        if n in {2, 3, 5, 7, 8, 9, 15, 65, 112, 113, 114}:
            a, b, cc = prefix
            records[n] = (c, prefix, [fib[i] for i in stack], cc-a, projective_record(a, b))

    def refine(w):
        return "".join(RULE[c] for c in w)

    blocks = ["C"]
    for _ in range(9):
        blocks.append(refine(blocks[-1]))
    assert word[:8] == blocks[4] and word[:9] == blocks[4]+"C"
    assert refine(word[:8]) == word[:13] and refine(word[:9]) == word[:15]
    assert word[:112] == blocks[9]+blocks[6]+blocks[1]
    assert word[:113] == blocks[9]+blocks[6]+blocks[2]
    for n in range(114):
        a,b,c = prefix_counts(n)
        expected = (a+b+(c-a), a, a+b+(c-a))
        assert prefix_counts(2*expected[0]+expected[1]) == expected
    assert projective_record(*prefix_counts(13)[:2]) == 4

    for n, record in records.items():
        print(n, *record)
    assert [records[n][-1] for n in [2, 3, 5, 7, 8, 9, 15, 112, 113]] == [
        0, 1, 2, "fixed", 3, 3, 2, "fixed", 3]
    assert records[65][-1] == "zero vector"
    assert [n for n in range(2, 66) if projective_record(*prefix_counts(n)[:2]) == "zero vector"] == [65]
    assert [trace(matrix_power(n)) for n in (1, 2, 4)] == [1, 3, 7]
    for a in range(5):
        for b in range(5):
            x = projective_record(a, b)
            assert projective_record(a+b, a) == ((x+1)%5 if isinstance(x, int) else x)
    normalizer = {s for s in permutations(range(5))
                  if len({(s[(i+1)%5]-s[i])%5 for i in range(5)}) == 1}
    assert normalizer == {tuple((a*x+b)%5 for x in range(5))
                          for a in range(1, 5) for b in range(5)}
    assert len(normalizer) == 20

    for r in (6, 8, 10, 12):
        shift = 5*fib[r]
        base_diff = 5*fib[r-2]
        for n in range(limit):
            base, target = beatty_counts(n), beatty_counts(n+shift)
            passes = tuple(x%5 for x in base) == tuple(x%5 for x in target)
            # The two boundaries are tested by independent Beatty differences.
            crossed = [floor_alpha(n+i+shift)-floor_alpha(n+i)-base_diff for i in (1, 2)]
            assert sum(crossed) in (0, 1)
            assert passes == (sum(crossed) == 0)
    for n in (7, 8, 9):
        assert tuple(y-x for x,y in zip(prefix_counts(n), prefix_counts(n+105))) == (40, 25, 40)
    assert (prefix_counts(108)[0]-prefix_counts(3)[0]) == 40
    assert prefix_counts(108)[2]-prefix_counts(3)[2] == 41
    for n, scalar in [(5, 3), (15, 2), (105, 3)]:
        assert tuple(tuple(x % 5 for x in row) for row in matrix_power(n)) == (
            (scalar, 0), (0, scalar))
    print("4096 independent prefix/carry checks passed. Projective normalizer has order 20.")


if __name__ == "__main__":
    test()
