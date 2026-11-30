"""Replay the square-sum monodromy counts, Moser ports and cubic branch chart."""
from collections import Counter, deque
from itertools import combinations, permutations, product
from math import isqrt

import sympy as sp

primes = tuple(sp.primerange(2, 100))
core = frozenset(primes[:6])
middle = {17, 19, 23, 31, 47}
outer = {29, 41, 59, 71}
ogg = core | middle | outer


def square_edges(vertices):
    return {(a, b) for a, b in combinations(sorted(vertices), 2) if isqrt(a+b)**2 == a+b}


def distances(edges, start):
    dist = {start: 0}
    queue = deque([start])
    while queue:
        vertex = queue.popleft()
        for a, b in edges:
            if vertex not in (a, b):
                continue
            nxt = a + b - vertex
            if nxt not in dist:
                dist[nxt] = dist[vertex] + 1
                queue.append(nxt)
    return dist


def compose(a, b):
    return tuple(a[i] for i in b)


def generated(generators, n):
    identity = tuple(range(n))
    group, stack = {identity}, [identity]
    while stack:
        word = stack.pop()
        for generator in generators:
            nxt = compose(word, generator)
            if nxt not in group:
                group.add(nxt)
                stack.append(nxt)
    return frozenset(group)


def verify_graphs():
    edges = square_edges(primes)
    assert len(edges) == 24 and set(primes) - set(distances(edges, 2)) == {37,43,67}
    assert square_edges(core) == {(2,7),(3,13),(5,11)}
    assert square_edges(middle) == {(17,19),(17,47)}
    assert square_edges(outer) == {(29,71),(41,59)}
    assert len(square_edges(ogg)) == 14 and len(distances(square_edges(ogg), 2)) == 15
    chords = [(47,53), (47,97), (61,83)]
    tree = edges - set(chords)
    assert len(tree) == 21 and len(distances(tree,2)) == 22
    cycles = [1+distances(tree,a)[b] for a,b in chords]
    assert cycles == [8,6,8]
    assert [len(square_edges(range(1,k+1))) for k in (25,97)] == [32,258]
    sign = lambda g: sum(g[i] > g[j] for i,j in combinations(range(3),2)) % 2
    S3 = tuple(permutations(range(3)))
    counts = Counter()
    for triple in product(S3, repeat=3):
        group = generated(triple,3)
        if len(group) in (3,6):
            counts[len(group),tuple(map(sign,triple))] += 1
    assert counts[3,(0,0,0)] == 26
    assert all(counts[6,s] == 24 for s in product(range(2),repeat=3) if any(s))
    print('Tree chords and lengths:', list(zip(chords,cycles)), 'cubic covers: 28 S3 and 13 cyclic.')

    match = (1,0,3,2,5,4)
    id6 = tuple(range(6))
    seconds = [s for s in permutations(range(6)) if compose(s,s)==id6 and
               all(s[i] not in (i,match[i]) for i in range(6))]
    groups = {generated((match,s),6) for s in seconds}
    assert len(seconds)==8 and len(groups)==4 and all(len(g)==6 for g in groups)
    shell = [(a,b) for a,b in product(range(-3,4),repeat=2) if a*a+a*b+b*b==3]
    assert len(shell)==6
    print('Six-port matching: 8 partners, 4 generated regular subgroups. Moser norm-three shell:',shell)


def verify_branch_chart():
    x,c,r,t,L = sp.symbols('x c r t L')
    num = x**2*(2*c+3-(c+2)*x)
    den = c*x+1
    critical = -(2*c+3)/(c*(c+2))
    deriv = num.diff(x)*den-num*den.diff(x)
    assert sp.factor(deriv + 2*c*(c+2)*x*(x-1)*(x-critical)) == 0
    lam = -(2*c+3)**3/(c**3*(c+2))
    assert sp.factor(num.subs(x,critical)/den.subs(x,critical)-lam)==0
    poly = L*c**3*(c+2)+(2*c+3)**3
    assert sp.factor(sp.discriminant(poly,c)+3*(324*L*(L-1))**2)==0
    for p,expected in [(5,0),(53,24)]:
        hist=Counter()
        for k in range(p):
            if k*(k+2)%p:
                v=-(2*k+3)**3*pow(k**3*(k+2),-1,p)%p
                if v not in (0,1):
                    hist[v]+=1
        assert len(hist)==expected and all(n==2 for n in hist.values())
    quad = sp.cancel(((2*r*t-1)*(t-2)-r**3*(2*t-1)*(r*t-2))/(1-r))
    quartic = (r-1)**4-12*r**2
    assert sp.factor(sp.discriminant(quad,t)-(r-1)**2*quartic)==0
    U=sp.symbols('U')
    test=sp.cancel(((U*r**2-1+2*r)**2-quartic)/r**2)
    assert sp.factor(sp.discriminant(test,r)-8*((U-1)**3+8))==0
    for p,n in [(5,6),(7,12)]:
        assert 1+sum((y*y-x**3-1)%p==0 for x,y in product(range(p),repeat=2))==n
    assert sum((y*y-x**3+36*x)%7==0 for x,y in product(range(7),repeat=2))==7
    print('Four-sheet cross-ratio discriminant, finite descent, and distinct-branch residue counts verified.')


if __name__=='__main__':
    verify_graphs()
    verify_branch_chart()
