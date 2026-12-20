"""Exact block budgets and small supporting controls for the lifting lemma."""
from itertools import combinations, product
from math import prod

from fermat_adjacent_marks import DIVISORS, certify, transform, word_at


def require(condition):
    if not condition:
        raise ArithmeticError("block bound")


def budget(n, d, s):
    b = (2*d*(s+1))**s // ((s+1)*s**s)
    return b, (1 << n)//(d*(s+1)*b)


def check_box(k, d, s):
    """All tuples of s distinct nonzero positions. Check the simultaneous span."""
    L = budget(k.bit_length()-1, d, s)[0]
    tests = 0
    for ts in combinations(range(1, k), s):
        for b in range(1, min(L, k)+1):
            v = [(b*t+k//2) % k-k//2 for t in (0, *ts)]
            if (max(v)-min(v))*d*(s+1) <= k*s:
                break
        else:
            raise ArithmeticError("span")
        tests += 1
    return tests


def finite_words():
    tests = 0
    for n in range(5, 10):
        k = 1 << n
        P = (1 << k)+1
        known = DIVISORS[n]
        ps = known+[P//prod(known)]
        require(prod(ps) == P and len(ps) == len(set(ps)))
        for p in ps:
            certify(p)
        factors = [(p, 1) for p in ps]
        left = word_at(1, factors, k)
        marks = left | word_at(27, factors, k)
        c = sum(y+1 in marks for y in marks)
        for y in marks:
            if y+1 in marks:
                require(y*(y+1) % P == 0)
        for t in range(4, k):
            for low, high in product(range(4), (1, 2, 3)):
                A = low+(high << t)
                expected = (len(marks)-2*c)*(1 << A.bit_count())+c*(1 << (A+1).bit_count())
                require(len(transform(marks, A)) == expected)
                tests += 1
    print("two short blocks on F5..F9", tests)


def main():
    for d, R, choices in [(2, 1, range(10, 15)), (4, 6, [8, 9]),
                           (8, 11, [6]), (14, 11, [4, 5])]:
        for s in choices:
            b, J = budget(33, d, s)
            length = (((1 << J)-1-R)//s+1).bit_length()-1
            require(R+s*((1 << length)-1) < 1 << J)
            print("n=33 d,s,b,J,ell", d, s, b, J, length)
    for i in (58, 59):
        print("clock", i, 28*3**i+12, 1 << budget(33, 2, 12)[1])
        require((28*3**i+12 < 1 << budget(33, 2, 12)[1]) == (i == 58))
    print("span tests", sum(check_box(k, d, s) for k in (8, 16, 32, 64)
                            for d in (2, 4, 14) for s in (1, 2, 3)))
    finite_words()


if __name__ == "__main__":
    main()
