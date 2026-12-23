"""Finite controls for terminal shifts, free-block separation and window spacing."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import factorial, isqrt, prod


def require(condition, label):
    if not condition:
        raise ValueError(label)


def constants():
    primes = [p for p in range(3, 501, 2)
              if all(p % d for d in range(2, isqrt(p)+1))]
    rho = prod(1-F(1, p)**((p-1)//2) for p in primes if p <= 13)
    require(rho > F(6381, 10000) and rho-F(1, 5*13**5) > F(638, 1000), "content")
    small = F(0)
    for p in primes:
        d = (p-1)//2
        count = sum((p**(d-1) - int(j % p == 0))
                    for j in range(-7, 8) if j)
        small += F(count, p*(p**d-1))
    require(small < F(2946, 1000) and small + F(15, 500) < F(301, 100), "small primes")
    for p in [5, 7]:
        d = (p-1)//2
        small -= (14-2*(7//p)*F(1, p**(d-1)))/(p*p*(1-F(1, p**d)))
    require(small+F(15, 500) < F(216, 100), "small loss excluding 5 and 7")
    require(sum(F(18, 25)**i/factorial(i) for i in range(6)) > F(47, 23),
            "large prime reciprocal range")
    require(F(18, 25)+F(53, 47) < F(185, 100), "large prime cost")
    A, B = F(19, 24)*F(293, 342), F(20, 24)*F(294, 342)
    budget = F(1184, 100)*A-F(185, 100)-F(43, 5)*B
    require(budget > F(19, 1000), "surplus")
    require(3**105 < 2**167, "energy exponent")
    print("small loss (partial)", float(small), "surplus >", float(budget))


def windows():
    # Parameterize the right endpoints in units of 1/3.
    ends = [12*j+offset for offset in (0, 188, 376) for j in range(1, 17)]
    n = len(ends)
    require(n == 48 and {b-a for a, b in zip(ends, ends[1:])} == {8, 12}, "spacing")
    for i, b in enumerate(ends):
        high = F(b, 4)-2*(i//16)
        require(high % 3 == 0 and high > 0, "octal end")
        require(192*(i//16) < b <= 192*(i//16+1), "constant D")
    require(F(8, 7)**4 > 1 and F(8, 7)**4 < 2, "width below 1/3")
    require(F(1, 2) - 20*F(1, 80) < F(1258, 4000), "drift contradiction")
    print(n, "windows checked")


def reversal_energy():
    for w in range(1, 9):
        rev = [int(format(i, "0%db" % w)[::-1], 2) for i in range(1 << w)]
        dif = Counter((i-j, a-b) for i, a in enumerate(rev)
                      for j, b in enumerate(rev))
        require(sum(c*c for c in dif.values()) == 6**w, w)
    print("reversal energy through eight bits")


def alternating():
    blocks = ((0, 1), (3, 4), (6, 7), (9, 10))
    n = 11

    def b(x):
        return 1 + sum((1-x[i])*x[j]*((1 << (j-i-1)) + int(j == i+1))
                       for i in range(n) for j in range(i+1, n))

    def within(x, which):
        return b([bit if i in which else 0 for i, bit in enumerate(x)])-1

    for p in (3, 5, 7, 11):
        for word in product((0, 1), repeat=n):
            _, u, v, e = [sum((1 << i)*word[i] for i in block) for block in blocks]
            r, s, t, _ = [sum(pow(2, -i, p)*word[i] for i in block) for block in blocks]
            A = set(blocks[0]+blocks[2]+(2, 5, 8))
            B = set(blocks[1]+blocks[3]+(2, 5, 8))
            mixed = b(word)-within(word, A)-within(word, B)-1+within(word, A&B)
            require((2*mixed+(r+t)*(u+e)+s*v-t*u) % p == 0, (word, p))
    print("four-block alternating sign including all spacer settings")


if __name__ == "__main__":
    constants()
    windows()
    reversal_energy()
    alternating()
