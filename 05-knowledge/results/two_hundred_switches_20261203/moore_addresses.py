"""Verify the 200 square lifts, a 50-address quotient, and the 13-flip address decoder."""
from collections import Counter
from itertools import combinations, product
from random import Random


def cyclic(i, j):
    return (j-i) % 5 in (1, 2)


def lex_arc(x, y):
    return next(cyclic(i, j) for i, j in zip(x, y) if i != j)


def join(graph, a, b):
    graph[a].add(b)
    graph[b].add(a)


def moore_small():
    for width in (1, 5):
        sites = list(product(range(2), range(width), range(5)))
        graph = {v: set() for v in sites}
        for s, i, x in sites:
            join(graph, (s,i,x), (s,i,(x + 1 + s) % 5))
        for i, j, x in product(range(width), range(width), range(5)):
            join(graph, (0,i,x), (1,j,(x+i*j) % 5))
        assert all(len(graph[v]) == width+2 for v in sites)
        for u, v in combinations(sites, 2):
            assert len(graph[u] & graph[v]) == int(v not in graph[u])
    return graph


def canonical_cycle(seq):
    return min(tuple(seq[k:]+seq[:k]) for k in range(len(seq)))


def rectangle_lifts(graph):
    cycles = {}
    for (i,k), (j,l) in product(combinations(range(5),2), repeat=2):
        for left, right in ((j,l), (l,j)):
            cycle, x = [], 0
            delta = (i-k)*(left-right) % 5
            for _ in range(5):
                y = (x+i*left) % 5
                z = (y-k*left) % 5
                h = (z+k*right) % 5
                cycle.extend([(0,i,x),(1,left,y),(0,k,z),(1,right,h)])
                x = (h-i*right) % 5
            assert x == 0 and len(set(cycle)) == 20
            assert all(b in graph[a] for a,b in zip(cycle, cycle[1:]+cycle[:1]))
            key = canonical_cycle(cycle)
            assert key not in cycles
            cycles[key] = delta
    assert Counter(cycles.values()) == {1:50, 2:50, 3:50, 4:50}
    def transformed(c, power):
        return canonical_cycle([(s,pow((2,3)[s],power,5)*i % 5,x) for s,i,x in c])
    fixed = [sum(transformed(c,k)==c for c in cycles) for k in range(4)]
    # The order-200 group of the two named address pentagons has 100
    # shore-preserving actions. Verify all five lifts of each on actual edges.
    lift_count = 0
    for a,b in product(range(5), repeat=2):
        for s,t in product((1, -1), repeat=2):
            for shift in range(5):
                action = {}
                for side,i,x in graph:
                    if side == 0:
                        action[side,i,x] = (0,(s*i+a)%5,(s*t*x-s*b*i+shift)%5)
                    else:
                        action[side,i,x] = (1,(t*i+b)%5,(s*t*x+a*t*i+a*b+shift)%5)
                assert all(action[v] in graph[action[u]] for u in graph for v in graph[u])
                lift_count += 1
    assert lift_count == 500
    assert all((k+s*t)%5!=0 for k in (2,-2) for s,t in product((1,-1),repeat=2))
    print('lifts of the marked two-pentagon automorphisms:',lift_count)
    assert fixed == [200,0,8,0]
    annulus = [(a,b) for a in range(-12,13) for b in range(-12,13) if 7<abs(a)+abs(b)<=12]
    assert len(annulus) == 200 and all((a,b)!=(-a,-b) for a,b in annulus)
    print('oriented rectangle lifts, signed phases, fixed by powers of dilation:',len(cycles),Counter(cycles.values()),fixed)


def fifty():
    # Each ten-packet uses the single-arrow-synchronized two shores.
    sites = list(product(range(5), range(2), range(5)))
    def arc(v,w):
        t,s,i = v
        u,r,j = w
        if t != u: return cyclic(t,u)
        if s == r: return cyclic(i,j)
        return (s == 0) != (i == j == 0)
    def weight(v,w):
        t,s,i = v
        u,r,j = w
        if v == w: return 2
        if t != u: return 1
        if s != r: return 5 if i == j else 0
        return 5 if (i-j) % 5 in ((1,4) if s == 0 else (2,3)) else 0
    assert all(arc(v,w)!=arc(w,v) for v,w in combinations(sites,2))
    B = [[weight(v,w) for w in sites] for v in sites]
    assert all(sum(row)==57 for row in B)
    for i,j in product(range(50),repeat=2):
        assert sum(x*y for x,y in zip(B[i],B[j])) + B[i][j] == 65+56*(i==j)
    print('fifty-address quotient: 2500 exact entries')


def five_cycle_order(rows, points, origin):
    order = [origin]
    for _ in range(4):
        i = order[-1]
        wins = [j for j in points if rows[i] >> j & 1]
        assert len(wins) == 2
        a,b = wins
        order.append(a if rows[a] >> b & 1 else b)
    assert set(order)==set(points)
    return order


def distance_parts(rows):
    n = len(rows)
    pending = set(range(n))
    parts = []
    while pending:
        a = min(pending)
        near = {b for b in range(n)
                if ((rows[a]^rows[b]) & ~((1<<a)|(1<<b))).bit_count() <= 5}
        assert len(near) == 5 and near <= pending
        parts.append(sorted(near))
        pending -= near
    return parts


def quotient(rows, parts):
    return [sum(1<<j for j,q in enumerate(parts) if i!=j and
                sum((rows[a]>>b)&1 for a in p for b in q)>12)
            for i,p in enumerate(parts)]


def decode(rows):
    leaves = distance_parts(rows)
    middle = quotient(rows,leaves)
    groups = distance_parts(middle)
    outer = quotient(middle,groups)
    marks = {}
    mate = {}
    for i,j in combinations(range(25),2):
        minority = [(a,b) for a in leaves[i] for b in leaves[j]
                    if ((rows[a]>>b)&1) != ((middle[i]>>j)&1)]
        if minority:
            assert len(minority)==1 and i not in marks and j not in marks
            marks[i],marks[j] = minority[0]
            mate[i],mate[j] = j,i
    left, = set(range(25))-marks.keys()
    g0, = [g for g in range(5) if left in groups[g]]
    outer_order = five_cycle_order(outer,range(5),g0)
    origins = {g0:left}
    for g in outer_order[1:]:
        origins[g], = (i for i in groups[g] if mate[i] in groups[g0])
    result = []
    for g in outer_order:
        for leaf in five_cycle_order(middle,groups[g],origins[g]):
            if leaf == left:
                size = sum(1<<i for i in leaves[leaf])
                old,new = ([i for i in leaves[leaf] if (size & rows[i]).bit_count()==d][0] for d in (1,3))
                corrected = rows.copy()
                corrected[old] ^= 1<<new
                corrected[new] ^= 1<<old
                result.extend(five_cycle_order(corrected,leaves[leaf],old))
            else:
                result.extend(five_cycle_order(rows,leaves[leaf],marks[leaf]))
    return result


def thirteen():
    labels = list(product(range(5),repeat=3))
    rows = [sum(1<<k for k,w in enumerate(labels) if v!=w and lex_arc(v,w)) for v in labels]
    edits = [((0,0,0),(0,0,1))]
    for g in range(1,5):
        edits.extend([((0,g,0),(g,0,0)),((g,1,0),(g,2,0)),((g,3,0),(g,4,0))])
    for a,b in edits:
        i,j = labels.index(a),labels.index(b)
        rows[i] ^= 1<<j
        rows[j] ^= 1<<i
    assert len(edits)==13 and decode(rows)==list(range(125))
    rng = Random(2451)
    for _ in range(5):
        p = list(range(125))
        rng.shuffle(p)
        permuted = [0]*125
        for i,mask in enumerate(rows):
            permuted[p[i]] = sum(1<<p[j] for j in range(125) if mask>>j&1)
        assert decode(permuted)==p
    print('thirteen reversals canonically identify 125 sites, including five relabellings')


if __name__=='__main__':
    rectangle_lifts(moore_small())
    fifty()
    thirteen()
