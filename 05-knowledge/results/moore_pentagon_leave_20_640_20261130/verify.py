#!/usr/bin/env python3
"""Replay the pentagon-port census and the three one-arc tournament witnesses."""
from collections import Counter
from itertools import combinations, permutations


def moore(A, d):
    assert len(A) == d*d+1
    assert all(len(N) == d for N in A)
    for u, v in combinations(range(len(A)), 2):
        assert (v in A[u]) + len(A[u] & A[v]) == 1


def graph(V, linked):
    return [{j for j, y in enumerate(V) if j != i and linked(x, y)}
            for i, x in enumerate(V)]


def hamilton_paths(n, mask):
    back = {t for i, t in enumerate(combinations(range(n), 2)) if mask >> i & 1}
    return sum(all(((i, j) not in back) if i < j else ((j, i) in back)
                   for i, j in zip(p, p[1:])) for p in permutations(range(n)))


def pentagons(A):
    def visit(path):
        if len(path) == 5:
            if path[0] in A[path[-1]] and path[1] < path[-1]:
                yield path
            return
        for v in A[path[-1]]:
            if v > path[0] and v not in path:
                yield from visit(path + (v,))
    for v in range(len(A)):
        yield from visit((v,))


def verify_shell(A, C):
    d, q = len(A[0]), len(A[0])-2
    S = [A[u]-set(C) for u in C]
    R = set(range(len(A)))-set(C)-set.union(*S)
    assert len(R) == q*(q-1)
    W = {r: tuple(next(iter(A[r] & T)) for T in S) for r in R}
    assert all(all(len(A[r] & T) == 1 for T in S) for r in R)
    assert all(len(A[r] & R) == d-5 for r in R)
    # Missing pairs are exactly the length-one and length-two links on the
    # pentagram cover. These are tested separately from any graph spectrum.
    for i, j in combinations(range(5), 2):
        seen = {(w[i], w[j]) for w in W.values()}
        leave = {(u,v) for u in S[i] for v in S[j]} - seen
        assert len(seen) == len(R)
        assert len(leave) == q
        assert leave == {(u,v) for u in S[i] for v in S[j]
                         if v in A[u] or A[u] & A[v] & set.union(*S)}
    fixed = 0
    for start in S[0]:
        end = start
        for i in (2,4,1,3,0):
            end, = A[end] & S[i]
        fixed += end == start
    comp = []
    remaining = set(R)
    while remaining:
        Q = {remaining.pop()}
        done = set()
        while Q:
            x = Q.pop()
            done.add(x)
            Q |= (A[x] & R) - done
        remaining -= done
        comp.append(len(done))
    assert len({(r,w) for r in R for w in W[r]}) == 5*len(R)
    return fixed, tuple(sorted(comp))


def main():
    P = graph(list(combinations(range(5),2)), lambda x,y: not set(x)&set(y))
    V = [(a,i,x) for a in range(2) for i in range(5) for x in range(5)]
    def hs(u,v):
        a,i,x = u
        b,j,y = v
        if a == b:
            return i == j and (y-x) % 5 in (a+1,4-a)
        return (y-x if a == 0 else x-y) % 5 == i*j % 5
    H = graph(V, hs)
    for A,d,answer in [(P,3,{(1,()):12}),(H,7,{(5,(5,5,5,5)):1260})]:
        moore(A,d)
        votes = Counter(verify_shell(A,C) for C in pentagons(A))
        assert votes == answer, votes
        print(d, votes)
    for n,m,m2,h,h2 in [(5,4,260,5,9),(6,20,28,19,23),
                        (8,101879249,101879257,639,641)]:
        assert (m^m2).bit_count() == 1
        assert (hamilton_paths(n,m), hamilton_paths(n,m2)) == (h,h2)
        print(n,m,m2,h,h2)
    for a in (2,7):
        n=5*2**a
        s=sum(i for i in range(1,n) if n%i==0)
        assert s-1==7*(2**a-1)
    assert pow(2,32,641)==640
    assert (7-1)*(7-2)==30  # Twenty is the remote layer, not the full shell.
    assert 20*2**5 == 640
    q=55
    assert q*(q-1)==2970 and d*d+1==50
    a,b=1454,1245
    assert a+b==2699 and 7*a-8*b==218
    assert (52**5+a*7**5-b*8**5-275*51+265)==10*36383149
    tree=2970*(5*52**3-6*52**2+2*52)
    assert (52**6+a*7**6+b*8**6+275*141-765-tree)==12*1518993850


if __name__ == '__main__':
    main()
