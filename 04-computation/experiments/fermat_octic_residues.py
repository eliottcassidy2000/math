"""Exact checks of the eighth-power formulas for Fermat numbers."""
from itertools import combinations
from math import gcd, prod


def check(ok):
    if not ok:
        raise ArithmeticError("failed Fermat octic control")


def fermat(n):
    return (1 << (1 << n)) + 1


def sign(n, d):
    a = gcd(d, fermat(n - 1))
    check((fermat(n) - 2) % (15 * d) == 0)
    check((d - 1) % 16 == (a - 1) % (1 << (n + 1)) == 0)
    return (-1)**((d - 1)//16 + ((a - 1) >> (n + 1)))


def jacobi(n, order):
    # Evaluate the defining sum exactly in the power basis.
    p = fermat(n)
    base = pow(fermat(n - 2) - 1, 8//order, p)
    powers = {pow(base, i, p): i for i in range(order)}
    check(len(powers) == order)
    half = order//2
    coeff = [0]*half
    for t in range(2, p):
        j = powers[pow(t*(1-t), (p-1)//order, p)]
        coeff[j % half] += 1 if j < half else -1
    return coeff


def verify_base(n):
    p = fermat(n)
    b = fermat(n - 2) - 1
    a = b*b
    e = (p - 1)//8
    check(jacobi(n, 8) == [a - 1, -b, 0, -b])
    check(jacobi(n, 4) == [-1, -a])
    divisors = 0
    middle = [fermat(j) for j in range(2, n)]
    check(15*prod(middle) == p - 2)
    for k in range(len(middle) + 1):
        for subset in combinations(middle, k):
            d = prod(subset)
            s = sign(n, d)
            epsilon = -1 if n == 3 else 1
            for m, z in [(1, 1), (3, b**3), (5, epsilon*b), (15, -epsilon)]:
                check(pow(m*d, e, p) == (s*z) % p)
                check(pow(m*d, 2*e, p) == (z*z) % p)
                divisors += 1
    print("n", n, "all divisors", divisors, "Jacobi sums verified")


def main():
    for n in (3, 4):
        verify_base(n)
    check(pow(5, 32, 257) == 253 and pow(17, 32, 257) == 1)
    check(pow(3, 2, 17) == 9)  # n = 2 lies outside the theorem.
    check(pow(17, (fermat(5) - 1)//8, fermat(5)) == 3423775113)
    for n in range(5, 13):
        p = fermat(n)
        b = fermat(n - 2) - 1
        e = (p - 1)//8
        check(pow(3, 4*e, p) != p - 1)
        check(pow(3, e, p) != b**3)
        check(pow(5, e, p) != b)
        check(pow(15, e, p) != p - 1)
        check(pow(17, e, p) != p - 1)
        for j in range(3, n - 1):
            check(pow(fermat(j), e, p) != 1)
        check(pow(fermat(n - 1), e, p) == 1)
    print("n = 5 through 12 fail 3, 5, 15, 17 and all middle terms")
    print("the adjacent term always passes")


if __name__ == "__main__":
    main()
