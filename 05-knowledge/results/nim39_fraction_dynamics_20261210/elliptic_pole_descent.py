"""Finite checks for the pole median, Paley child traces, and the nested path on 19."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb


def lower_median(values):
    return sorted(values)[(len(values)-1)//2]


def check_medians():
    for n in range(3, 26, 2):
        poles = [3 + 2*sum(a != b for a, b in zip(signs, signs[1:]))
                 for signs in product((-1, 1), repeat=(n-1)//2)]
        gaps = (n-3)//2
        assert Counter(poles) == {3+2*j: 2*comb(gaps, j) for j in range(gaps+1)}
        assert lower_median(poles) == 3+2*(gaps//2)
    print('lower-median depth records:', [3] + [3+2**k for k in range(1, 7)])


def field(q):
    """Prime fields and the cubic extension F3[u]/(u³−u+1)."""
    if q != 27:
        return lambda x, y: (x-y) % q, lambda x, y: (x*y) % q
    digits = [tuple((x//3**j) % 3 for j in range(3)) for x in range(27)]

    def encode(coeff):
        return sum((c % 3) * 3**j for j, c in enumerate(coeff))

    def sub(x, y):
        return encode(a-b for a, b in zip(digits[x], digits[y]))

    def mul(x, y):
        coeff = [0]*5
        for i, a in enumerate(digits[x]):
            for j, b in enumerate(digits[y]):
                coeff[i+j] += a*b
        for k in (4, 3):
            coeff[k-2] += coeff[k]
            coeff[k-3] -= coeff[k]
        return encode(coeff[:3])

    return sub, mul


def newform_coefficients(limit):
    """Expand eta(2z)^4 eta(4z)^4 with integer arithmetic."""
    coeff = [0, 1] + [0]*(limit-1)
    for step in (2, 4):
        for exponent in range(step, limit + 1, step):
            for _ in range(4):
                for j in range(limit, exponent-1, -1):
                    coeff[j] -= coeff[j-exponent]
    return coeff


def check_field(q, eigenvalues):
    sub, mul = field(q)
    squares = {mul(x, x) for x in range(1, q)}
    assert len(squares) == (q-1)//2
    chi = [0] + [1 if x in squares else -1 for x in range(1, q)]
    affine = tuple(range(q))

    def sign(i, j):
        return chi[sub(j, i)]

    def child(vertices, a, b):
        return tuple(z for z in vertices if z in (a, b) or sign(a, z) != sign(b, z))

    B = child(affine, 0, 1)
    assert B == tuple(t for t in affine if chi[mul(t, sub(t, 1))] <= 0)
    size = len(B)
    assert size == (q+3)//2 and child(B, 0, 1) == B
    # In the nodal parametrization we quotient O and the field's rational slopes.
    nodal = Counter({0: 1})
    for s in affine:
        denominator = sub(mul(s, s), sub(0, 1))
        inverse = next(x for x in affine if mul(denominator, x) == 1)
        nodal[inverse] += 1
    assert set(nodal) == set(B)
    assert all(nodal[t] == (1 if t in (0, 1) else 2) for t in B)
    traces = {}
    for t in B:
        degree = sum(sign(t, x) == 1 for x in B)
        if t in (0, 1):
            assert 2*degree == size-1
        else:
            trace = -sum(chi[mul(mul(x, sub(x, 1)), sub(x, t))] for x in affine)
            assert trace == 4*degree - 2*(size-1)
            traces[t] = trace
    cyclic_root_sum = sum(trace**2 for t, trace in traces.items()
                          if sign(1, t) == 1 and sign(t, 0) == 1)
    assert 3*sum(a*a for a in traces.values()) == (q-3)*(q+1) + 2*cyclic_root_sum
    hecke = eigenvalues[q] if q != 27 else eigenvalues[3]**3 - 3*27*eigenvalues[3]
    assert 2*sum(a*a for a in traces.values()) == (q-2)*(q+1) + hecke
    assert (any(traces.values())) == (q != 3)
    if q == 27:
        assert sum(a != 0 for a in traces.values()) >= (27-3)//2
    counts = Counter(len(child(B, a, b)) for a, b in combinations(B, 2))
    assert 16*sum(k*v for k, v in counts.items()) == (
        8*(size+3)*comb(size, 2) - sum(a*a for a in traces.values()))
    if q != 19:
        return
    assert counts == {5: 6, 6: 16, 7: 20, 8: 12, 11: 1}
    assert [traces[t] for t in B[2:]] == [0, 4, -8, -4, 0, 4, 8, -4, 0]

    @cache
    def paths(vertices, required):
        if not required:
            cyclic = all(sum(sign(v, w) == 1 for w in vertices) == 1 for v in vertices)
            return Counter({'cyclic' if cyclic else 'transitive': 1})
        answers = Counter()
        for a, b in combinations(vertices, 2):
            keep = child(vertices, a, b)
            if len(keep) == required[0]:
                answers.update(paths(keep, required[1:]))
        return answers

    answers = paths(B, (7, 5, 3))
    assert answers == {'cyclic': 282, 'transitive': 52}
    vertices = affine
    for a, b, size in [(0, 1, 11), (0, 2, 7), (0, 4, 5), (2, 4, 3)]:
        vertices = child(vertices, a, b)
        assert len(vertices) == size
    assert vertices == (0, 2, 4) and paths(vertices, ()) == {'cyclic': 1}
    print('Paley(19) grandchild orders:', sorted(counts.items()))
    print('Paths 19/11/7/5/3 for first marks 0,1:', dict(answers))


if __name__ == '__main__':
    check_medians()
    orders = [q for q in range(3, 128, 4) if all(q % p for p in range(2, int(q**0.5)+1))]
    coefficients = newform_coefficients(max(orders))
    for order in [*orders, 27]:
        check_field(order, coefficients)
    print('Nodal fibers, traces, nonregularity and grandchild means verified for', orders, 'and 27.')
