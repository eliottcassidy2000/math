"""Exact controls for the labelled observer and the rank lost by averaging."""
from itertools import combinations, permutations
from math import comb
from fractions import Fraction

from two import check


def squares(n, orders):
    edges = list(combinations(range(n), 2))
    masks = [sum(1 << i for i, (x, y) in enumerate(edges)
                 if w.index(x) > w.index(y)) for w in orders]
    return lambda T: tuple((len(edges)-2*(T ^ m).bit_count())**2 for m in masks)


def path(n, cyclic=False):
    order = list(range(n))
    pairs = []
    for t in range(n):
        swaps = list(range(t % 2, n-1, 2))
        if cyclic and t == n-1:
            swaps[-2:] = swaps[-2:][::-1]
        for j in swaps:
            pairs.append(tuple(order[j:j+2]))
            order[j], order[j+1] = order[j+1], order[j]
    check(order == list(reversed(range(n))))
    check(sorted(pairs) == list(combinations(range(n), 2)))
    for a, b in zip(pairs, pairs[1:] + (pairs[:1] if cyclic else [])):
        check(set(a).isdisjoint(b))
    return pairs


def recovery(n):
    # At n=6 the signs never hit zero, so test the bare walk.
    if n == 6:
        order = list(range(n))
        orders = []
        for a, b in path(n):
            orders.append(tuple(order))
            j = order.index(a)
            order[j], order[j+1] = order[j+1], order[j]
    else:
        orders = []
        for a, b in combinations(range(1, n), 2):
            for triple in permutations((0, a, b)):
                orders.append(triple + tuple(i for i in range(n) if i not in triple))
    read = squares(n, orders)
    total = 1 << (comb(n, 2)-1)
    check(len({read(T) for T in range(total)}) == total)
    print("N", n, "orders", len(orders), "distinct modulo converse", total)


def session58():
    # The two laws from Session 58, section 5. Each numerator is out of 32.
    plus = {2:1, 8:3, 10:9, 80:1, 89:6, 144:3, 153:3, 154:3, 156:3}
    minus = {5:1, 9:3, 18:6, 20:3, 72:2, 81:3, 87:1, 88:1, 140:3, 145:3, 148:3, 152:3}
    check(sum(plus.values()) == sum(minus.values()) == 32)
    # Find the first nonzero Walsh expectation on these randomly labelled laws.
    # The total sign of an order depends on the mask convention only through
    # a global reversal. Every character tested here has even degree.
    edges = list(combinations(range(6), 2))
    index = {e: i for i, e in enumerate(edges)}
    profile = [0]*(1 << len(edges))
    for order in permutations(range(6)):
        perm = [index[tuple(sorted((order[i],order[j])))] for i,j in edges]
        flip = sum(1 << t for t,(i,j) in enumerate(edges) if order[i] > order[j])
        for law, sign in ((plus,1), (minus,-1)):
            for T, weight in law.items():
                m = sum(((T >> k) & 1) << t for t,k in enumerate(perm))
                profile[m ^ flip] += sign*weight
    step = 1
    while step < len(profile):
        for i in range(0, len(profile), 2*step):
            for j in range(i, i+step):
                x, y = profile[j], profile[j+step]
                profile[j], profile[j+step] = x+y, x-y
        step *= 2
    support = [i for i,x in enumerate(profile) if x and i.bit_count() % 2 == 0]
    print("Session 58 nonzero even Walsh degrees", sorted({i.bit_count() for i in support}))
    check({i.bit_count() for i in support} == {8})
    gap = Fraction(profile[255], 32*720)
    check(gap == Fraction(4,15) and profile[255 ^ 1 ^ (1 << index[1,5])] == 0)
    print("mask 255 expectation gap", gap)
    # Direct observation of the mixed fourth moment, independent of the transform.
    def contrast(a,b,c,d):
        left = [a,b,c,d]+[i for i in range(6) if i not in (a,b,c,d)]
        reads = squares(6, [left, [b,a]+left[2:], [a,b,d,c]+left[4:], [b,a,d,c]+left[4:]])
        return lambda T: sum(x*s for x,s in zip(reads(T),(1,-1,-1,1)))//8
    D = [contrast(0,2,1,3), contrast(0,3,1,4), contrast(0,4,1,2)]
    reads = squares(6, [list(t)+[2,3,4] for t in ((1,5,0),(0,5,1),(5,0,1),(1,0,5))])
    def fourth(T):
        z = sum(x*s for x,s in zip(reads(T),(1,1,-1,-1)))//8
        return D[0](T)*D[1](T)*D[2](T)*z
    direct = 0
    for order in permutations(range(6)):
        for law, sign in ((plus,1), (minus,-1)):
            for T, weight in law.items():
                def backward(i,j):
                    a,b = order[i],order[j]
                    bit = (T >> index[min(a,b),max(a,b)]) & 1
                    return bit ^ int(a>b)
                m = sum(backward(i,j) << t for t,(i,j) in enumerate(edges))
                direct += sign*weight*fourth(m)
    check(Fraction(direct,32*720) == gap)
    print("shared-label fourth-moment contrast gap", gap)


if __name__ == "__main__":
    for n in range(3,7):
        recovery(n)
    for n in range(7,65):
        path(n, True)
    print("cyclic disjoint reversals passed for N=7..64")
    session58()
