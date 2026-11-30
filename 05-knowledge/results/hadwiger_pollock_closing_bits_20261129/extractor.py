"""Exact tournament completions and public-time fairness certificates."""
from collections import Counter, defaultdict
from itertools import product
from math import comb


def require(condition, label):
    if not condition:
        raise ValueError(label)


def arc(rows, v, w):
    return rows[v] >> w & 1


def tournament(bits, online=False):
    """Source 0, hub 1, consecutive cycle labels starting at 2."""
    dummy = 3 if online else 0
    size = 2 + dummy + len(bits)
    require(size >= 5, "cycle too short")
    rows = [sum(1 << j for j in range(i + 1, size)) for i in range(size)]

    def backward(lo, hi):
        rows[lo] &= ~(1 << hi)
        rows[hi] |= 1 << lo

    if online:
        # The initial cycle and every successive longer cycle close at label 2.
        for last in range(4, size):
            backward(2, last)
    else:
        backward(2, size - 1)
    for i, bit in enumerate(bits, 2 + dummy):
        if bit:
            backward(0, i)
    return rows


def test_host():
    count = 0
    for online, sizes in [(False, range(3, 9)), (True, range(1, 9))]:
        for size in sizes:
            for bits in product((0, 1), repeat=size):
                rows = tournament(bits, online)
                n = len(rows)
                require(all(not arc(rows, a, a) for a in range(n)), "loop")
                require(all(arc(rows, a, b) + arc(rows, b, a) == 1
                            for a in range(n) for b in range(a)), "orientation")
                if online and size > 1:
                    previous = tournament(bits[:-1], True)
                    mask = (1 << (n-1)) - 1
                    require([row & mask for row in rows[:-1]] == previous, "extension")
                for end, bit in enumerate(bits, 5 if online else 2):
                    path = [0, 1, *range(end + 1, n), *range(2, end + 1)]
                    require(sorted(path) == list(range(n)), "spanning")
                    require(all(arc(rows, a, b) for a, b in zip(path, path[1:])), "path")
                    require(arc(rows, end, 0) == bit, "closure")
                count += 1
    return count


def critical(word):
    return next((i for i, bit in enumerate(word) if bit != word[0]), None)


def dyadic(word):
    symbols = word
    width = 1
    while len(symbols) > 1:
        for i in range(0, len(symbols), 2):
            if symbols[i] != symbols[i+1]:
                return i * width, width
        symbols = symbols[::2]
        width *= 2
    raise ValueError("constant word")


def shell(m):
    for leading in (0, 1):
        for tail in product((0, 1), repeat=m):
            word = (leading,) * m + tail
            if critical(word) is not None:
                yield word


def test_dyadic():
    total = 0
    records = []
    for m in (1, 2, 4, 8):
        fibers = defaultdict(Counter)
        for word in shell(m):
            where, r = dyadic(word)
            start, left, right, end = (word[:where], word[where:where+r],
                                        word[where+r:where+2*r], word[where+2*r:])
            other = start + right + left + end
            require(m <= critical(other) < 2*m and dyadic(other) == (where, r), "swap")
            require(word[where] != other[where] and sum(other) == sum(word), "fair")
            transcript = (where, r, sum(word), start, end)
            fibers[transcript][word[where]] += 1
            if m in (1, 2, 4):
                records.append(((m, transcript), word[where]))
            total += 1
        require(all(cell == {0: 1, 1: 1} for cell in fibers.values()), "public path")
    pairs = defaultdict(Counter)
    for (tx, x), (ty, y) in product(records, repeat=2):
        pairs[tx, ty][x, y] += 1
    expected = Counter(product((0, 1), repeat=2))
    require(all(cell == expected for cell in pairs.values()), "two independent closures")
    return total, len(pairs)


def translate(mask):
    """Bit j of the answer is the coefficient of x^j in g(1+x)."""
    transformed = 0
    for j in range(mask.bit_length()):
        if mask >> j & 1:
            for i in range(j + 1):
                transformed ^= (comb(j, i) % 2) << i
    return transformed


def test_time_cells(max_run=11):
    """Enumerate words, then every possible nonempty critical-value subset."""
    t = max_run + 1
    classes = defaultdict(Counter)
    for word in product((0, 1), repeat=t):
        n = critical(word)
        if n is not None:
            classes[n][sum(word)] += 1
    total = balanced = 0
    for mask in range(1, 1 << max_run):
        subset = [i+1 for i in range(max_run) if mask >> i & 1]
        size = Counter()
        for n in subset:
            size.update(classes[n])
        invariant = translate(mask) == mask
        require(invariant == all(count % 2 == 0 for count in size.values()), "weight test")
        if invariant:
            a, b = subset[0], subset[-1]
            require(b >= 2*a - 1, "span bound")
            if b == 2*a - 1:
                require(subset == [a+j for j in range(a) if j & (a-1) == j], "boundary")
            balanced += 1
        total += 1
    require(translate((1 << 4) | (1 << 8)) == (1 << 4) | (1 << 8), "sparse cell")
    require(translate(1 << 2) != 1 << 2, "revealing n=3")
    # A basis is 1,y,...,y^floor((max_run-1)/2), y=x(x+1).
    expected = 2 ** ((max_run-1)//2 + 1) - 1
    require(balanced == expected, "invariant dimension")
    return balanced, total


def test_two_coordinate_obstruction():
    words = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    for i in range(4):
        for j in range(i + 1, 4):
            projected = {(word[i], word[j]) for word in words}
            require(len(projected) == 3, "two raw indices lose a pattern")


if __name__ == "__main__":
    test_two_coordinate_obstruction()
    print(f"Literal common-start tournaments checked: {test_host()}")
    words, profiles = test_dyadic()
    print(f"Dyadic words checked: {words}. Full two-output public transcripts: {profiles}")
    balanced, cells = test_time_cells()
    print(f"Exactly {balanced} of {cells} nonempty public cells balance through critical value 11")
