"""Finite controls for the geometric A002061 packet. Run with ordinary Python 3."""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, isqrt, prod


def A(n):
    return n*n-n+1


def tri(i):
    return i*(i+1)//2


def square(x):
    return isqrt(x)**2 == x


def graph_and_tournament():
    edges = {frozenset((i,j)) for i,j in combinations(range(1,16),2) if square(i+j)}
    path = (8,1,15,10,6,3,13,12,4,5,11,14,2,7,9)
    assert sorted(path) == list(range(1,16))
    used = {frozenset(edge) for edge in zip(path, path[1:])}
    assert edges == used | {frozenset((1,3))}
    assert [2*tri(i)+1 for i in range(1,6)] == [3,7,13,21,31]
    for n in range(1,15):
        # The full graph is a path plus one chord; its unique cycle uses 15.
        assert not {1,3,6,10,15} <= set(range(1,n+1))

    def literal_count(n, flipped):
        def beats(i,j):
            return (i < j) ^ ((min(i,j),max(i,j)) in flipped)
        return sum(all(beats(i,j) for i,j in zip(p,p[1:])) for p in permutations(range(n)))

    for n in range(3,9):
        assert literal_count(n, {(0,n-1)}) == 1 + 2**(n-2)
    for n in range(1,5):
        pairs=list(combinations(range(n),2))
        assert max(literal_count(n, {p for j,p in enumerate(pairs) if mask >> j & 1})
                   for mask in range(1<<len(pairs))) <= 5


def all_starts(d):
    factors = d*d-1
    starts = []
    for a in range(1,isqrt(factors)+1):
        if factors % a:
            continue
        b = factors//a
        if (a+b)%4 or (b-a-2*(d+1))%4:
            continue
        i = (b-a-2*(d+1))//4
        if i >= 1:
            s = (a+b)//4
            assert tri(i)+tri(i+d) == s*s
            starts.append((i,s))
    return sorted(starts)


def chord_spans():
    for d in range(2,401):
        starts = all_starts(d)
        assert bool(starts) == ((d%2==0 and d>=4) or (d%8 in (1,7) and d>=15))
        if d <= 60:
            assert [i for i,s in starts] == [i for i in range(1,d*d//4+1)
                                             if square(tri(i)+tri(i+d))]
    assert all_starts(17) == [(8,19)]
    assert tri(8)+tri(25)==19**2


def eisenstein_product(left,right):
    a,b=left
    c,d=right
    return a*c-b*d, a*d+b*c-b*d


def torsion():
    assert eisenstein_product((2,1),(2,-1)) == (5,1)
    assert eisenstein_product((2,1),(3,-2)) == (8,1)
    groups = [(m,) for m in [*range(1,11),12]] + [(2,2*m) for m in range(1,5)]
    classes = Counter()
    for group in groups:
        counts = set()
        for n in range(1,22):
            a = A(n)
            response = prod(gcd(d,a) for d in group)
            assert response == prod(gcd(d,gcd(a,21)) for d in group)
            counts.add(response)
            assert gcd(a,2*n-1)==gcd(a,3)
        classes[tuple(sorted(counts))] += 1
    assert classes == {(1,):9,(1,3):5,(1,7):1}
    assert Counter(gcd(A(n),21) for n in range(1,22)) == {1:10,3:5,7:4,21:2}


def group_orders():
    M = 2**46*3**20*5**9*7**6*11**2*13**3*17*19*23*29*31*41*47*59*71
    B = 2**41*3**13*5**6*7**2*11*13*17*19*23*31*47
    primes=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71]
    visible = [p for p in primes if any(A(n)%p==0 for n in range(p))]
    assert visible==[3,7,13,19,31] and all(B%p==0 for p in visible)
    assert {p for p in visible if any(A(n)%p==0 for n in range(2,7))} == set(visible)-{19}
    assert A(8)==3*19
    def ratio(n):
        return gcd(A(n),M)//gcd(A(n),B)
    assert all(ratio(n)==1 for n in range(1,19)) and ratio(19)==7 and ratio(23)==13
    assert [n for n in range(343) if A(n)%343==0] == [19,325]

    def local_witness(p,gap_start,excess):
        if excess==0:
            return 0, p
        k=gap_start+excess
        pk=p**k
        roots = [r for r in range(pk) if A(r)%pk==0]
        assert len(roots)==2
        for digit in range(p):
            candidate = roots[0]+digit*pk
            if A(candidate)%(p*pk):
                return candidate,p*pk
        raise AssertionError("no exact valuation")

    for i,j in product(range(5),range(3)):
        x,a=local_witness(7,2,i)
        y,b=local_witness(13,1,j)
        n = x + a*(((y-x)*pow(a,-1,b))%b)
        assert ratio(n)==7**i*13**j


if __name__=="__main__":
    graph_and_tournament()
    chord_spans()
    torsion()
    group_orders()
    print("Pentagon, one-chord graphs, spans through 400, all 15 rational types and all 15 group-order ratios verified.")
