"""Prime certificates and exact phase corrections at F_2,...,F_8."""
from math import isqrt, prod

FACTORS = {
    2: [17],
    3: [257],
    4: [65537],
    5: [641, 6700417],
    6: [274177, 67280421310721],
    7: [59649589127497217, 5704689200685129054721],
    8: [1238926361552897,
        93461639715357977769163558199606896584051237541638188580280321],
}

# Distinct primes of p-1 for the recursive order certificate.
CERT = {
    67280421310721: [2, 5, 47, 373, 2998279],
    59649589127497217: [2, 116503103764643],
    116503103764643: [2, 7, 449, 18533742247],
    18533742247: [2, 3, 181, 1896229],
    5704689200685129054721: [2, 3, 5, 12497, 733803839347],
    733803839347: [2, 3, 2203, 55515497],
    1238926361552897: [2, 157, 3853149761],
    93461639715357977769163558199606896584051237541638188580280321: [2, 3, 5, 7, 13, 31618624099079, 1057372046781162536274034354686893329625329],
    31618624099079: [2, 1789, 10079, 876769],
    1057372046781162536274034354686893329625329: [2, 3, 8861, 10608557, 9243081088796207, 25353082741699],
    9243081088796207: [2, 20939, 220714482277],
    220714482277: [2, 3, 6130957841],
    25353082741699: [2, 3, 16879, 83447159],
}


def check(condition):
    if not condition:
        raise AssertionError("failed exact phase check")


def certify(p):
    if p < 10**10:
        check(p > 1 and all(p % i for i in range(2, isqrt(p)+1)))
        return
    remaining = p-1
    for q in CERT[p]:
        check(1 < q < p and remaining % q == 0)
        certify(q)
        while remaining % q == 0:
            remaining //= q
    check(remaining == 1)
    check(any(pow(t, p-1, p) == 1 and
              all(pow(t, (p-1)//q, p) != 1 for q in CERT[p])
              for t in range(2, 100)))


def correction(p, w):
    check((p-1) % w == 0 and pow(2, w//2, p) == p-1)
    v = 1
    for b in range(1, w, 2):
        v *= pow(1-pow(2, b, p), ((p-1)//w)*pow(b, -2, w), p)
        v %= p
    return next(t for t in range(w) if pow(2, t, p) == v)


def main():
    for j, factors in FACTORS.items():
        check(prod(factors) == (1 << (1 << j))+1)
        w = 2**(j+1)
        for p in factors:
            certify(p)
        shifts = [correction(p, w) for p in factors]
        print(j, w, shifts, sum(shifts) % w)
        check(sum(shifts) % w == (2 if j == 2 else 0))


if __name__ == "__main__":
    main()

