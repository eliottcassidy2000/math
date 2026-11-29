"""Correlations of two simultaneous Frobenius/arc flips from even path forests."""
from fractions import Fraction
from math import comb, factorial


def moments(n):
    variance = incident = disjoint = Fraction(0)
    for k in range(2, n, 2):
        for c in range(1, min(k//2,n-k) + 1):
            isolated = n-k-c
            forests = factorial(n)*comb(k//2-1,c-1)//(factorial(isolated)*factorial(c)*2**c)
            magnitude = Fraction(factorial(n-k), 2**(n-1-c))
            total = 4 * forests * magnitude**2
            variance += total*k / comb(n,2)
            incident += total*(k-c) / (n*comb(n-1,2))
            if n >= 4:
                disjoint += total*(comb(k,2)-k+c) / (3*comb(n,4))
    return variance, incident, disjoint


if __name__ == '__main__':
    for n in [6, 10, 11]:
        var, adjacent, separated = moments(n)
        print(n, 'variance', var, 'correlations', adjacent/var, separated/var)
