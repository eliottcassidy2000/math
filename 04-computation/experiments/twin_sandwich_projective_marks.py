"""The three matching stabilizers, the centered reading and the Fermat tower."""
from fractions import Fraction
from itertools import permutations, product
from math import gcd, prod

from fermat_adjacent_marks import DIVISORS, certify, word_at


def require(ok):
    if not ok:
        raise ArithmeticError("quartet control")


def cross(x, p):
    a, b, c, d = x
    return (c-a)*(d-b)*pow((d-a)*(c-b), -1, p) % p


def projective(p):
    x = (-2, -1, 1, 2)
    return {f for f in permutations(range(4))
            if cross([x[i] for i in f], p) == cross(x, p)}


def direct(p):
    x = [i % p for i in (-2, -1, 1, 2)]
    seen, fixed = set(), set()
    for a, b, c, d in product(range(p), repeat=4):
        if (a*d-b*c) % p == 0 or next(i for i in (a, b, c, d) if i) != 1:
            continue
        if not all((c*i+d) % p for i in x):
            continue
        z = [((a*i+b)*pow(c*i+d, -1, p)) % p for i in x]
        if set(z) == set(x):
            f = tuple(x.index(t) for t in z)
            seen.add(f)
            if b == 0:
                fixed.add(f)
    return seen, len(fixed)


def fields():
    expected = {5: (3, 2, 1, 0), 7: (2, 3, 0, 1), 17: (1, 0, 3, 2)}
    for p in range(5, 502):
        if any(p % i == 0 for i in range(2, p)):
            continue
        group = projective(p)
        require(len(group) == (8 if p in expected else 12 if p == 73 else 4))
        if p in expected:
            k = expected[p]
            require(all(all(k[f[i]] == f[k[i]] for i in range(4)) for f in group))
        if p in (5, 7, 11, 17):
            actual, pin = direct(p)
            require(actual == group and pin == (4 if p == 5 else 2))
            print("p, unpinned, pin fixed", p, len(group), pin)
    print("p=73", len(projective(73)))


def digits():
    def q(i):
        b = Fraction(4)**i
        return Fraction(5, 3)*(b-1)/(b+1)

    for i in range(-96, 97):
        a = q(i)
        require(q(-i) == -a)
        require(a.numerator*pow(a.denominator, -1, 27) % 27
                == (i+9*((i+1)//3)) % 27)
        b = q(i+1)
        require((b-a-1)*(25+9*a) == -9*a*(a+1))
    print("signed steps -96..96", [str(q(i)) for i in range(-2, 3)])


def fermat(n):
    k = 1 << n
    P = (1 << k)+1
    ps = DIVISORS.get(n, [])
    ps = ps+[P//prod(ps)]
    require(prod(ps) == P and len(ps) == len(set(ps)))
    for p in ps:
        certify(p)
    a = 1 << (k//2)
    named = [v % P for v in (-a, -1, 1, a)]
    require(all(gcd(x-y, P) == 1 for x in named for y in named if x != y))
    require((2*cross(named, P)-1) % P == 0)
    require(sum(cross(z, P) == cross(named, P) for z in permutations(named)) == 8)
    lifts = [(P//p)*pow(P//p, -1, p) for p in ps]
    subgroup = {sum(c*t for c, t in zip(vec, lifts)) % P
                for vec in product((1, -1), repeat=len(ps))}
    require(all(u*u % P == 1 for u in subgroup))
    marks = word_at(1, [(p, 1) for p in ps], k)
    starts = {(u-1)//2 for u in subgroup if u % 2 and u != 1}
    require(starts == {y for y in marks if y+1 in marks})
    print("F", n, "center size, pairs", len(subgroup), len(starts))


if __name__ == "__main__":
    digits()
    fields()
    for n in range(1, 10):
        fermat(n)
