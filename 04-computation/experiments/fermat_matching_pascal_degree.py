"""Orbit computations accompanying research/fermat-three-matchings-and-pascal-degree.md."""

from itertools import combinations_with_replacement, permutations


def require(condition, message):
    if not condition:
        raise ValueError(message)


def actions(q, name):
    if name == "translations":
        return [tuple(i ^ a for i in range(q)) for a in range(q)]
    return [p for p in permutations(range(q))
            if name == "all" or all(p[i ^ 1] == p[i] ^ 1 for i in range(q))]


def least_degree(r, q, name):
    """Test functions are one unknown per orbit of the color multiplicities."""
    group = actions(q, name)
    codes = {}
    lookup = {}
    rows = []
    for symbols in combinations_with_replacement(range(q), r):
        counts = tuple(symbols.count(j) for j in range(q))
        orbit = min(tuple(counts[i] for i in p) for p in group)
        lookup[counts] = 1 << codes.setdefault(orbit, len(codes))
        rows.append((sum(bin(c).count("1") for c in symbols), symbols))

    # Each mask per position specifies which variables are in a monomial.
    # Its Boolean coefficient is the XOR of function values over its submasks.
    def row(symbols):
        support = {(0,) * q}
        for symbol in symbols:
            nxt = set()
            for counts in support:
                for c in range(q):
                    if c & ~symbol == 0:
                        new = list(counts)
                        new[c] += 1
                        nxt.symmetric_difference_update([tuple(new)])
            support = nxt
        result = 0
        for counts in support:
            result ^= lookup[counts]
        return result

    # As coefficients vanish in descending degree, find the first nonconstant
    # orbit forced to agree with the constant. One lower degree is impossible.
    basis = {}

    def reduce_row(value):
        while value and value.bit_length() in basis:
            value ^= basis[value.bit_length()]
        return value

    for degree, symbols in sorted(rows, reverse=True):
        value = reduce_row(row(symbols))
        if value:
            basis[value.bit_length()] = value
            if any(not reduce_row(1 ^ (1 << i)) for i in range(1, len(codes))):
                return degree
    raise ValueError("missing separation boundary")


def main():
    for r in range(2, 11):
        h = 1 << ((r - 1).bit_length() - 1)
        d = h + min(h, r & -r) - 1
        result = [least_degree(r, q, name) for q, name in
                  [(2, "translations"), (4, "translations"), (4, "J"), (4, "all")]]
        require(result == [d, d, 2*d, 2*d], (r, result))
        print(r, *result)
    for n in range(3, 11):
        modulus = (1 << (1 << n)) + 1
        for j in range(n):
            q = 1 << (1 << j)
            ratio = (q+1)**2 * pow(4*q, -1, modulus) % modulus
            tests = [2*ratio-1, ratio-2, ratio+1, ratio**2-ratio+1]
            polys = [q*q+1, q*q-6*q+1, q*q+6*q+1, q**4+14*q*q+1]
            for x, y, den in zip(tests, polys, [2*q, 4*q, 4*q, 16*q*q]):
                require((x*den-y) % modulus == 0, (j, n, x, y))
            require([y % modulus == 0 for y in polys] ==
                    [j == n-1, False, False, False], (n, j))
    print("dyadic ladders n=3..10 OK")


if __name__ == "__main__":
    main()
