"""Exact expectations and directed triangle witnesses for ordered Moore completions."""
from fractions import Fraction
from itertools import combinations, permutations
from math import comb


def beta(a, b):
    return Fraction(1, (a+b-1)*comb(a+b-2, a-1))


def clean_probability(private, between):
    return 2*sum(comb(private,j)*beta(j+1,j+1)*beta(between+2*j+2,private-j+1)
                 for j in range(private+1))


def triangle_counts(neighbors, order):
    index = {v: i for i,v in enumerate(order)}
    out = {u: {v for v in order if u != v and ((index[u]<index[v]) != (v in neighbors[u]))}
           for u in order}
    return {frozenset((u,v)): {w for w in out[v] if u in out[w]} for u in order for v in out[u]}


def check_grid(neighbors, r, s):
    left = neighbors[r]-{s}
    right = neighbors[s]-{r}
    middle = set(neighbors)-left-right-{r,s}
    order = [*sorted(left),s,*sorted(middle,reverse=True),r,*sorted(right)]
    counts = triangle_counts(neighbors,order)
    d = len(left)+1
    assert all(counts.values())
    coords = {next(iter(counts[frozenset((u,v))])): (u,v) for u in left for v in right}
    assert all(counts[frozenset((u,v))] == neighbors[u] & neighbors[v] for u in left for v in right)
    assert set(coords) == middle and len(coords) == len(left)*len(right)
    assert all(len(counts[frozenset((u,r))]) == (d-1)*(d-2) for u in left)
    assert all(len(counts[frozenset((s,v))]) == (d-1)*(d-2) for v in right)
    assert counts[frozenset((s,r))] == middle
    assert all(len(counts[frozenset((u,v))]) == d-1 for shore in (left|{s},right|{r})
               for u,v in combinations(shore,2))
    rank = {v:i for i,v in enumerate(order)}
    for x,y in combinations(middle,2):
        row,col = coords[x]
        if row != coords[y][0]:
            x_to_y = row not in counts[frozenset((x,y))]
        else:
            x_to_y = col in counts[frozenset((x,y))]
        assert x_to_y == ((rank[x]<rank[y]) != (y in neighbors[x]))
    for shore, root, axis in ((left,s,0),(right,r,1)):
        for u,v in combinations(shore|{root},2):
            if u == root:
                u,v = v,u
            witness = next(x for x in middle if coords[x][axis] == u)
            cyclic = witness in counts[frozenset((u,v))]
            assert (cyclic if axis==0 else not cyclic) == (rank[u]<rank[v])


def controls():
    pentagon = {i:{(i-1)%5,(i+1)%5} for i in range(5)}
    seen = [0,0]
    for order in permutations(pentagon):
        for pair,cycles in triangle_counts(pentagon,order).items():
            u,v = pair
            if not cycles:
                seen[int(u in pentagon[v])]+=1
    assert [Fraction(v,120) for v in seen] == [5*clean_probability(1,1),5*clean_probability(1,1)]

    pairs = list(combinations(range(5),2))
    petersen = {i:{j for j,b in enumerate(pairs) if set(a).isdisjoint(b)} for i,a in enumerate(pairs)}
    for r in petersen:
        for s in petersen[r]:
            check_grid(petersen,r,s)

    hs = {(side,i,x):set() for side in range(2) for i in range(5) for x in range(5)}
    def edge(a,b):
        hs[a].add(b)
        hs[b].add(a)
    for i in range(5):
        for x in range(5):
            edge((0,i,x),(0,i,(x+1)%5))
            edge((1,i,x),(1,i,(x+2)%5))
            for j in range(5):
                edge((0,i,x),(1,j,(x+i*j)%5))
    for s in hs[(0,0,0)]:
        check_grid(hs,(0,0,0),s)


if __name__ == "__main__":
    controls()
    expected_blank = 5_187_000*clean_probability(56,1)
    expected_edge = 92_625*clean_probability(56,3136)
    assert Fraction(11010284,100000) < expected_blank < Fraction(11010285,100000)
    assert Fraction(1387,10**36) < expected_edge < Fraction(1388,10**36)
    assert expected_blank+111*expected_edge < 111
    assert 57*57*56==181944
    print("Expected triangle-free nonedges and graph edges:", float(expected_blank),float(expected_edge))
    print("Petersen all 30 oriented root edges and seven Hoffman–Singleton rooted controls passed")
