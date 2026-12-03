"""Exact checks for the pentagram, the blue counterfeit and the prime clock."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import gcd, isqrt


def arc(rows, i, j):
    return (rows[i] >> j) & 1


def free_edges(n):
    return [(i,j) for i,j in combinations(range(n), 2) if j > i+1]


def frame(n, edges, bits):
    rows = [0]*n
    for i in range(n-1):
        rows[i] |= 1 << (i+1)
    for k, (i,j) in enumerate(edges):
        if bits >> k & 1:
            i,j = j,i
        rows[i] |= 1 << j
    return rows


def path_masks(rows, edges):
    counts = Counter()
    for order in permutations(range(len(rows))):
        if all(arc(rows,u,v) for u,v in zip(order,order[1:])):
            counts[sum(arc(rows,order[j],order[i]) << k
                       for k,(i,j) in enumerate(edges))] += 1
    return counts


def modules(rows):
    n = len(rows)
    return [s for k in range(2,n) for s in combinations(range(n),k)
            if all(len({arc(rows,v,u) for u in s})==1
                   for v in range(n) if v not in s)]


def five():
    n = 5
    edges = free_edges(n)
    reflected = [edges.index((4-j,4-i)) for i,j in edges]
    corner = 1 << edges.index((0,4))
    def reflect(x):
        return sum((x >> k & 1) << r for k,r in enumerate(reflected))
    def closed(x):
        return bool(x & corner)
    rows = [frame(5,edges,x) for x in range(64)]
    paths = [path_masks(a,edges) for a in rows]
    node = [min(min(paths[x]),min(paths[reflect(x)])) for x in range(64)]
    folded = defaultdict(set)
    lines = []
    for x in range(64):
        if closed(x):
            continue
        y = 63^x
        color = 'blue' if x == reflect(x) else 'black'
        score = tuple(r.bit_count() for r in rows[x])
        folded[color,min(score,tuple(4-d for d in reversed(score)))].add((node[x],node[y]))
        if color == 'blue':
            lines.append((node[y],node[x]))
    assert all(len({a for a,b in cells}) == 1 or len({b for a,b in cells}) == 1
               for cells in folded.values())
    assert (4,6) in lines and (22,13) in lines and (22,6) in lines and (4,13) not in lines
    print('Eight blue arrows closed to open',sorted(lines))
    scores = defaultdict(list)
    for x in range(64):
        scores[closed(x),tuple(r.bit_count() for r in rows[x])].append(x)
    repeats = sorted(tuple(batch) for batch in scores.values() if len(batch)>1)
    assert repeats == [(18,41), (22,45)]
    for x in (18,41,22,45):
        print('five-frame', x, 'node', node[x], 'paths', sum(paths[x].values()), 'modules', modules(rows[x]))
    assert nodes_for_prime_frames(rows, node) == {5,13,22}
    assert set(modules(rows[41])) == {(0,3),(1,4)}
    assert not modules(rows[18])
    # Fold each individual score on the two frames related by reflection.
    def forces_table(positions):
        groups = defaultdict(set)
        for x in range(64):
            if closed(x) or x > reflect(x):
                continue
            score = [row.bit_count() for row in rows[x]]
            tag = tuple(tuple(sorted((score[i],4-score[4-i]))) for i in positions)
            groups[x==reflect(x),tag].add((node[x],node[63^x]))
        return all(len({a for a,b in cells}) == 1 or len({b for a,b in cells}) == 1
                   for cells in groups.values())
    assert not any(forces_table((i,)) for i in range(5))
    optimal = {pair for pair in combinations(range(5),2) if forces_table(pair)}
    assert optimal == {(0,1),(0,3),(1,4),(3,4)}
    print('Optimal pairs of individually folded score readings:', sorted(optimal))


def nodes_for_prime_frames(rows, node):
    return {k for a,k in zip(rows,node) if not modules(a)}


def platonic_and_fano():
    # Full masks here have ten bits, unlike the six-bit fixed-spine words.
    edges = list(combinations(range(5),2))
    def board(m):
        rows = [0]*5
        for k, (a,b) in enumerate(edges):
            if m >> k & 1:
                a,b = b,a
            rows[a] |= 1 << b
        return rows
    # Vertices 0=N, 1..5 upper pentagon, 6..10 lower pentagon, 11=S.
    adj = set()
    for i in range(5):
        a,b=1+i,6+i
        for u,v in ((0,a),(11,b),(a,1+(i+1)%5),(b,6+(i+1)%5),
                    (a,b),(a,6+(i-1)%5)):
            adj.add(frozenset((u,v)))
    ico_words = [
        (76,613,341,217,668,710,355,313,410,682,806,947),
        (725,326,105,284,202,556,821,467,697,918,739,298),
    ]
    fano_words = [
        (40,68,402,674,209,305,660),
        (152,276,97,689,290,194,548),
    ]
    ico = {m:(i,b) for b,sheet in enumerate(ico_words) for i,m in enumerate(sheet)}
    fano = {m:(i,b) for b,sheet in enumerate(fano_words) for i,m in enumerate(sheet,1)}
    boards = {m:board(m) for m in range(1024)}
    def score(m):
        return tuple(v.bit_count() for v in boards[m])
    assert set(ico) == {m for m in boards if score(m)==(2,2,2,2,2)}
    assert set(fano) == {m for m in boards if score(m)==(3,2,2,2,1)}
    for coordinates, geometry in [(ico,'icosahedron'),(fano,'Fano plane')]:
        for u,v in combinations(coordinates,2):
            (a,b),(c,d)=coordinates[u],coordinates[v]
            base_edge=(frozenset((a,c)) in adj if geometry=='icosahedron'
                       else (a & c).bit_count()%2==1)
            assert ((u^v).bit_count()==3) == (b!=d and base_edge)
    corner = 1 << edges.index((0,4))
    interior = {m^corner for m in ico if m & corner}
    assert set(fano)-interior == {40,152} and (40^152).bit_count()==3
    assert sum((u^v).bit_count()==3 for u,v in combinations(interior,2))==21
    for m,(j,side) in fano.items():
        height=sum(path_masks(boards[m],free_edges(5)).values())
        assert height == (15 if j==1 else 11 if j&1 else 13)
    print('Icosahedral double: 24 vertices, 60 edges. Fano nonincidences: 14 vertices, 28 edges.')
    print('Opening the chord identifies a common 12-vertex, 21-edge subgraph.')


def generated(n, g):
    seq = [1]
    v = g % n
    while v != 1:
        seq.append(v)
        v = (v*g) % n
    return seq


def prime(n):
    return n > 1 and all(n%d for d in range(2,isqrt(n)+1))


def roots(n):
    return [g for g in range(1,n) if gcd(g,n)==1 and len(generated(n,g))==n-1]


def orbit_check(n):
    h=(n-1)//2
    match=set()
    for choices in product((0,1), repeat=h-1):
        D=frozenset([1]+[n-i if b else i for i,b in zip(range(2,h+1),choices)])
        desired=D.symmetric_difference((1,n-1))
        for g in range(1,n):
            if gcd(g,n)==1 and {(d*g)%n for d in D}==desired:
                match.add((g,D))
    expected={(g,frozenset(generated(n,g)[:h])) for g in roots(n)} if prime(n) else set()
    assert match == expected
    return len(match)


def circle(p, D, flipped):
    rows=[sum(1 << ((i+d)%p) for d in D) for i in range(p)]
    rows[-flipped] ^= 1
    rows[0] ^= 1 << (p-flipped)
    return rows


def small_clocks():
    for n in range(3,22,2):
        print('single defect on odd modulus',n,'normalized solutions',orbit_check(n))
    for p in (5,7):
        roots_p=roots(p)
        D=generated(p,roots_p[0])[:(p-1)//2]
        modlists=[modules(circle(p,D,t)) for t in (1,D[-1])]
        assert [len(s) for s in modlists] == ([0,2] if p==5 else [0,0])
    for m,n in ((2,1),(4,1),(16,1),(256,1),(4,3)):
        c=m*m+n*n
        r=m*pow(n,-1,c)%c
        assert r*r % c == c-1
        reps=set(range(1,(c+1)//2))
        orbits={min(x,c-x,r*x%c,(-r*x)%c) for x in reps}
        assert len(orbits)==(c-1)//4
        for D in (reps,{c-x if x%3 else x for x in reps}):
            assert len(D-{r*x%c for x in D}) == len(orbits)
        print('Gaussian quarter turn',c,'defects',len(orbits))


if __name__ == '__main__':
    five()
    platonic_and_fano()
    small_clocks()
