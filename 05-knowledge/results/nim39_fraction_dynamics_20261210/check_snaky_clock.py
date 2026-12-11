"""Read inverse Collatz pair multipliers from the native Snaky fork graph."""

from itertools import combinations, product
from math import gcd


M = ((6,2,2), (2,2,0), (1,0,1))
IDENTITY = ((1,0,0), (0,1,0), (0,0,1))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b))
                 for row in a)


def determinant(a):
    (i,j,k), (l,m,n), (p,q,r) = a
    return i*(m*r-n*q) - j*(l*r-n*p) + k*(l*q-m*p)


def minors(a):
    for i,j in combinations(range(3),2):
        for k,l in combinations(range(3),2):
            yield a[i][k]*a[j][l] - a[i][l]*a[j][k]


def matrix_check():
    power = IDENTITY
    for _ in range(5):
        power = multiply(power,M)
    b = [[3*power[i][j]-4*IDENTITY[i][j] for j in range(3)] for i in range(3)]
    d1, d2, d3 = gcd(*(v for row in b for v in row)), gcd(*minors(b)), abs(determinant(b))
    assert (d1,d2//d1,d3//d2) == (1,76,57988)

    readers = ((1,2,0),(1,0,3))
    power = IDENTITY
    scalars = {}
    for h in range(1,91):
        power = tuple(tuple(x%19 for x in row) for row in multiply(power,M))
        after = multiply(readers,power)
        s = after[0][0] % 19
        if all((after[i][j]-s*readers[i][j])%19 == 0
               for i in range(2) for j in range(3)):
            scalars[h] = s
    assert scalars == {h:pow(14,h//5,19) for h in range(5,91,5)}
    assert next(h for h,s in scalars.items() if s == 3) == 35
    assert next(h for h,s in scalars.items() if s == 2) == 65
    w = ((6,-3,-4),)
    assert all((a+2*b)%19 == 0 for a,b in zip(multiply(w,M)[0],w[0]))


def literal_walks():
    edges = [(0,i) for i in (2,3,4,5,6,7)] + [(1,2),(1,3),(6,8),(7,9)]
    walks = [1] + [0]*9
    terms = []
    for h in range(181):
        if h%10 == 0:
            root,opposite = walks[:2]
            assert walks[8] == walks[9]
            term = (root+2*opposite)%19
            assert term == (root+3*walks[8])%19 == pow(14,h//10,19)
            quadratic = term*term
            assert (root%19,opposite%19,walks[8]%19) == (
                10*(term+quadratic)%19, 5*(term-quadratic)%19, 16*(term-quadratic)%19)
            terms.append(term)
        following = [0]*10
        for a,b in edges:
            following[a] += walks[b]
            following[b] += walks[a]
        walks = following
    assert set(terms[:18]) == set(range(1,19)) and terms[18] == 1
    return terms


def word_check(terms):
    for mask in product((False,True),repeat=12):
        word = [letter for use_01 in mask for letter in ((0,1) if use_01 else (1,0))]
        shift = sum((12 if use_01 else 6)*t for use_01,t in zip(mask,terms))
        for x in (0,1):
            actual = x
            for digit in reversed(word):
                actual = (2*actual if digit == 0 else (2*actual-1)*13)%19
            assert actual == (terms[len(mask)]*x+shift)%19


def two_marks(terms):
    weights = terms[:18]
    def reading(indices):
        marked = [weights[j] for j in indices]
        return sum(marked)%19, sum(t*t for t in marked)%19

    for pair in combinations(range(18),2):
        s1,s2 = reading(pair)
        constant = (s1*s1-s2)*10
        recovered = tuple(j for j,t in enumerate(weights) if (t*t-s1*t+constant)%19 == 0)
        assert recovered == pair
    assert reading((0,9,12)) == reading((1,2,5)) == (11,9)


if __name__ == "__main__":
    matrix_check()
    terms = literal_walks()
    word_check(terms)
    two_marks(terms)
    print("Smith 1,76,57988; two physical fork readings at 19; 4096 word maps; 153 marked pairs")
