"""Test the common-origin, rank and high-bit decompositions on small paths."""
from itertools import product


def p(j, x):
    return int((j & x) == j)


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            k = v.bit_length()
            if k not in basis:
                basis[k] = v
                break
            v ^= basis[k]
    return len(basis)


def run_indicator(q, x, D):
    # For every maximal run of q, test the corresponding modular interval.
    unit = D
    while q:
        if not (q & 1):
            q >>= 1
            unit *= 2
            continue
        length = unit
        while q & 1:
            q >>= 1
            unit *= 2
        if x % unit < unit - length:
            return 0
    return 1


def sample(a, b, moves):
    # Prior vertices start at c=0 and occupy 0,...,a. The last move
    # after the last order is immaterial to the contribution.
    v = a
    terms = [(a+1, v)]
    for j, right in enumerate(moves, start=a+2):
        v += right
        terms.append((j, v))
    L = 1 << (b+1).bit_length()
    values = [sum(p(j, z-i) for j, z in terms) & 1 for i in range(L)]
    coeff = [sum(x for i, x in enumerate(values) if (i & j) == i) & 1
             for j in range(L)]
    orders = [j for j, x in enumerate(coeff) if x]
    assert min(orders) > a and max(orders) == b+1
    D = 1 << (b-a).bit_length()
    Q = (b+1)//D
    for j in orders:
        assert j//D in (Q-1, Q)
    for i in range(-L, L):
        word = 0
        for j in orders:
            q = j//D
            common = Q & (Q-1)
            word ^= p(j % D, i) * p(common*D, i) * run_indicator(q ^ common, i, D)
        assert word == values[i % L]
    for B in (2, 4, 8):
        blocks = (b+1)//B-(a+1)//B+1
        for phase in range(B):
            rows = (sum(values[(i+phase+k) % L] << k for k in range(B))
                    for i in range(0, L, B))
            assert rank(rows) <= blocks + int(phase != 0)


if __name__ == "__main__":
    cases = 0
    for a, d in product(range(17), range(1, 8)):
        for moves in product((0, 1), repeat=d-1):
            sample(a, a+d-1, moves)
            cases += 1
    print(cases, "odd stretches")

