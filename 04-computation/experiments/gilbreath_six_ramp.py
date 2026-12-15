"""Exact checks for the prescribed two-plateau ramp."""
from itertools import accumulate
from math import isqrt

HOLES = {
    3: {0: 2},
    5: {3: 1},
    7: {5: 2},
    11: {0: 10, 3: 10, 7: 4, 8: 8, 9: 4},
    13: {7: 5},
    17: {3: 1, 16: 4},
}


def check(ok):
    if not ok:
        raise AssertionError("two-plateau check failed")


def q(j):
    return 24+4*j*j


def r(n, t):
    return 3*t*t+(8*n-3)*t+4*n*n+22


def word(n, m):
    return ([6, 6] + [2+4*j for j in range(n-1)] +
            [4*n-3+3*t+int(t == m) for t in range(m+1)])


def path(w):
    rows = [w]
    while len(w) > 1:
        w = [abs(a-b) for a, b in zip(w, w[1:])]
        rows.append(w)
    j = 0
    carried = [w[0]]
    for v in reversed(rows[:-1]):
        j += int(v[j] < v[j+1])
        carried.append(v[j])
    return carried[::-1]


def primes(n):
    return [p for p in range(2, n+1) if all(p % h for h in range(2, isqrt(p)+1))]


def main():
    for p, holes in HOLES.items():
        check({(pow(2,k,p)+1) % p for k in range(5,245,12)} == set(holes))
        for n, omitted in holes.items():
            used = {0, 12 % p} | {q(i) % p for i in range(p)}
            used |= {(r(n,t)+e) % p for t in range(p) for e in (0,2)}
            check(omitted not in used)
    pairs = 0
    for p in primes(199):
        if p < 19:
            continue
        first = {q(j) % p for j in range(p)}
        for n in range(p):
            second = {r(n,t) % p for t in range(p)}
            check(4*len(first & second) >= p-1)
            pairs += 1
    n = 33
    for m in range(1, n-1):
        w = word(n,m)
        check(path(w) == [6]+[4]*n+[3]*m+[2])
        offsets = list(accumulate((2*x for x in w), initial=0))
        check(offsets == [0,12]+[q(i) for i in range(n)]+
              [r(n,t) for t in range(m)]+[r(n,m)+2])
        for p in primes(len(offsets)):
            check(len({x % p for x in offsets}) < p)
    # Cross the first nonzero Lucas return with an unperturbed endpoint.
    m = n-1
    w = word(n,m)
    w[-1] -= 1
    check(path(w) == [6]+[4]*n+[3]*m+[2])
    check(path(word(n,m))[-1] == 3)
    print("small prime phases:", sum(map(len,HOLES.values())))
    print("large prime and phase pairs:", pairs)
    print("integer paths and complete wheels:", n-2)


if __name__ == "__main__":
    main()
