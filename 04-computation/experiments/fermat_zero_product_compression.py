"""Exact small controls for Fermat zero-product carries and block comparisons."""
from collections import defaultdict
from itertools import combinations
from math import comb, prod

from fermat_adjacent_marks import DIVISORS, certify, word_at


def check(ok):
    if not ok:
        raise AssertionError("compression control")


def budget(l, t):
    h = (1+(t-2)//l).bit_length()-1
    return l*h+(t-2-l*((1 << h)-1))//(1 << h)


def product_bound(p, q):
    return comb(p+q-2, p-1)*budget(p+q-1, p*q)


def square_bound(p, q):
    return (1 << (p+q-2))*budget(p+q, p*p+q*q)


def signed(x, k):
    """Nonadjacent expansion, kept as a word, without a minimality claim."""
    a = 0
    out = []
    while x:
        if x % 2:
            sign = 2-x % 4
            x -= sign
            out.append((a % k, sign*(-1)**(a//k)))
        a += 1
        x //= 2
    return out


def records(k, X, Y, square):
    active, edges = {}, set()
    t = cost = n = 0
    words = [(X, Y, 1)] if not square else [(X, X, 1), (Y, Y, -1)]
    for left, right, factor in words:
        for (i, a) in left:
            for (j, b) in right:
                t += 1
                x, sign, h = i+j, factor*a*b, 0
                label = tuple(sorted((i//4, j//4)))
                while True:
                    place = (x+h) % k
                    if place not in active:
                        active[place] = x, sign, h, label
                        break
                    z, s, l, target = active.pop(place)
                    delta = h-l
                    wrap = (x-z+delta)//k
                    check(x-z == wrap*k-delta)
                    cost += (1 << abs(delta))-1
                    n += 1
                    if target != label:
                        edges.update((target, label))
                    else:
                        # Offsets within a type differ by at most six.
                        check(wrap == 0)
                    if s*(-1)**(wrap % 2) != sign:
                        break
                    if l < h:
                        x, sign, h, label = z, s, l, target
                    h += 1
    check(not active and cost <= t-2)
    return n, edges


def blocks(word):
    groups = defaultdict(int)
    for a, sign in word:
        groups[a//4] += sign << (a % 4)
    check(all(groups.values()))
    return groups


def control(n):
    k = 1 << n
    P = (1 << k)+1
    ps = DIVISORS[n]+[P//prod(DIVISORS[n])]
    check(prod(ps) == P and len(set(ps)) == len(ps))
    for p in ps:
        certify(p)
    starts = word_at(1, [(p, 1) for p in ps], k)
    pairs = sorted(y for y in starts if y+1 in starts)
    check(len(pairs) == (1 << (len(ps)-1))-1)
    for y in pairs:
        X, Y = signed(y, k), signed(y+1, k)
        U, V = signed(2*y+1, k), [(0, 1)]
        check(k <= product_bound(len(X), len(Y)))
        check(k <= square_bound(len(U), len(V)))
        r, edges = records(k, X, Y, False)
        t, _ = records(k, U, V, True)
        A, B = blocks(X), blocks(Y)
        tests = 0
        for i, j in combinations(sorted(A.keys() | B.keys()), 2):
            if A[i]*B[j]+A[j]*B[i]:
                check((i, j) in edges)
                tests += 1
        print(n, len(X), len(Y), len(U), r, t, tests)


if __name__ == "__main__":
    pmax = max(product_bound(i, j) for i in range(2, 30) for j in range(2, 32-i))
    smax = max(square_bound(i, j) for i in range(1, 27) for j in range(1, 28-i)
               if i+j >= 3)
    check(pmax == 7212964680 and smax == 124*2**25)
    print("upper bounds", pmax, smax)
    print("n |X| |Y| |U| product-rows square-rows required-crossings")
    for n in range(5, 10):
        control(n)
