"""Reproduce the parity transitions, character layers, and elliptic Petersen graph."""
from itertools import permutations
from collections import Counter

P = tuple(permutations(range(5)))
ALL = 31


def tetra(x):
    return (x**3-x)//6


def mask(indices, perm):
    return sum((indices[j] % 2) << i for i, j in enumerate(perm))


def cubes(h):
    for u in range(1, h+1):
        if h % u:
            continue
        for v in range(1, h//u+1):
            if h % (u*v):
                continue
            w = h//(u*v)
            for t in (2, 3):
                for y in (2, 3):
                    lo = (t, t+u+v, t+u+w, t+v+w, y)
                    hi = (t+u, t+v, t+w, t+u+v+w, y)
                    assert sum(tetra(i) for i in hi)-sum(tetra(i) for i in lo) == h
                    for p in P:
                        yield mask(lo, p), mask(hi, p)


def predicted(h):
    for x in range(32):
        for y in range(32):
            wx, wy = x.bit_count(), y.bit_count()
            if h % 2:
                if (wx, wy) in ((0,4),(4,0),(1,5),(5,1)):
                    yield x, y
            elif wx == wy:
                if wx in (2,3) and ((x^y).bit_count() == 4 or x == y):
                    yield x, y
                if wx not in (2,3) and h % 8 == 0 and x == y:
                    yield x, y


def field_index(i, step):
    return (1 << i) | (1 << ((i+step) % 5))


def cardinality_graph(labels, edges):
    """Cycles of length 5 through 10, counted without direction or basepoint."""
    neighbors = {x:set() for x in labels}
    for a,b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    assert all(len(n)==3 for n in neighbors.values())
    cycles = Counter()
    for start in labels:
        def visit(cur, seen):
            if len(seen) >= 3 and start in neighbors[cur]:
                cycles[len(seen)] += 1
            if len(seen) == 10:
                return
            for dest in neighbors[cur]:
                if dest > start and dest not in seen:
                    visit(dest, seen | {dest})
        visit(start, {start})
    return {k:n//2 for k,n in sorted(cycles.items())}


def torsion_graph(c, predicted_even):
    gamma = 1+5*c
    delta = 10*c % 25
    pts = {}
    for i in range(5):
        for step in (1,2):
            m = field_index(i, step)
            a = step*pow(gamma, i, 25) % 25
            pts[m], pts[m^ALL] = a, -a % 25
    assert sorted(pts.values()) == [a for a in range(25) if a % 5]
    graphs = [set(), set()]
    for x, a in pts.items():
        for y, b in pts.items():
            if (x,y) not in predicted_even or x==y:
                continue
            edge = tuple(sorted((a,b)))
            graphs[0].add(edge)
            same = a % 5 == b % 5
            if same:
                assert (a-b) % 25 in (delta, -delta % 25)
            elif a % 5 in (1,4):
                assert b == (2*gamma**2*a) % 25
            if same and a % 5 in (1,4):
                b = -b % 25
            graphs[1].add(tuple(sorted((a,b))))
    # G(10,2) by the explicit order beginning at E_0 on the positive sheet.
    outer = [(-1)**j * pow(gamma, 2*j, 25) % 25 for j in range(10)]
    inner = [2*gamma**2*a % 25 for a in outer]
    expected = {tuple(sorted(pair)) for j in range(10)
                for pair in ((outer[j], outer[(j+1)%10]),
                             (inner[j], inner[(j+2)%10]), (outer[j], inner[j]))}
    assert graphs[1] == expected
    return [cardinality_graph(list(pts.values()), graph) for graph in graphs]


def local_addresses(h):
    # All odd moduli in the proof are inherited. Check the two-adic condition
    # without duplicating every tuple under the common coordinate permutations.
    m = 64
    by_type = {}
    for u in sorted({1,h}):
        v, w = (1,h) if u==1 else (1,1)
        for t in range(2, 2+m):
            vtx = (t,t+u+v,t+u+w,t+v+w)
            for y in range(2, 2+2*m):
                lo = vtx+(y,)
                hi = (t+u,t+v,t+w,t+u+v+w,y)
                a,b=mask(lo, range(5)),mask(hi, range(5))
                key = (a.bit_count(), b.bit_count(), a==b)
                by_type.setdefault(key,set()).add(sum(map(tetra,lo))%m)
    for (a,b,eq), res in by_type.items():
        expected = {r for r in range(m) if (a!=5 or r%4==0)
                    and (b!=5 or (r+h)%4==0)}
        assert res==expected, (h,a,b,eq)
    return sorted((k,len(v)) for k,v in by_type.items())


def prime_curve(p):
    if p == 2:
        return 1+sum((y*y+y-x*x*(x-1)) % p == 0
                     for x in range(p) for y in range(p))
    total = p+1
    for x in range(p):
        discriminant = (1+4*x*x*(x-1)) % p
        if discriminant:
            total += 1 if pow(discriminant,(p-1)//2,p) == 1 else -1
    return total


def v5(n):
    s = 0
    while n % 5 == 0:
        s += 1
        n //= 5
    return s


if __name__ == '__main__':
    for h in range(1,25):
        obs = set(cubes(h))
        assert obs == set(predicted(h))
        if h in (1,2,4,8):
            print('gap',h,'states',len({a for a,_ in obs}), 'directed transitions',len(obs))
    predicted_even = set(predicted(2))
    for c in range(1,5):
        gra = torsion_graph(c, predicted_even)
        if c==1:
            print('short cycle counts for untwisted/twisted graphs:', gra)
    for h in (1,2,3,4,8,10,15,24):
        print('address counts mod 64',h,local_addresses(h))
    print('Fermat marks mod 11:',[ (pow(2,2**n,11)+1)%11 for n in range(9)])
    for p, expected in zip((2,3,5,17,257,65537),(5,5,5,20,260,65250)):
        count = prime_curve(p)
        assert count == expected
        trace = p+1-count
        prev,cur = 2,trace
        for d in range(2,126):
            prev,cur = cur,trace*cur-p*prev
            if d in (5,25,125):
                assert v5(p**d+1-cur) == v5(count)+{5:1,25:2,125:3}[d]
        print('Frobenius base',p,trace,count,'five-adic order exponent',v5(count))
