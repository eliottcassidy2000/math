"""Check a five-color Euler packet and the exact rank transport formula."""

from collections import Counter
from fractions import Fraction
from math import prod

from abc_pairing import check, fib_test, primes_through


def G(z):
    return (1-z)/(1-z**5)


def main():
    p, *n = (211, 2711, 6311, 6481, 8641)
    check(fib_test(p) and not any(map(fib_test,n)), "actual quintet")
    z = Fraction(1,p)
    check(G(z)**4 / (1-z)**4 == 1/(1-z**5)**4, "common variable")
    true = prod(G(Fraction(1,q)) for q in n) / (1-z)**4
    corrected = prod(G(Fraction(1,q))/G(z) for q in n)/(1-z**5)**4
    check(true == corrected and true != 1/(1-z**5)**4, "individual norms")

    primes = primes_through(20000)
    positive = sorted(p for p in primes if fib_test(p) for _ in range(4))
    negative = [p for p in primes if not fib_test(p)]
    for count in (4, 20, 100):
        left, right = positive[:count], negative[:count]
        increments = Counter(left)
        increments.subtract(right)
        cuts = sorted(increments)
        for exponent in (1,2):
            discrepancy = 0
            cost = 0
            for t, u in zip(cuts, cuts[1:]):
                discrepancy += increments[t]
                cost += abs(discrepancy) * (Fraction(1,t**exponent)-Fraction(1,u**exponent))
            direct = sum(abs(Fraction(1,p**exponent)-Fraction(1,q**exponent))
                         for p,q in zip(left,right))
            check(cost == direct, "crossing integral")
    print("Common-variable Euler identity, actual prime corrections and six rational transport sums agree.")


if __name__ == '__main__':
    main()
