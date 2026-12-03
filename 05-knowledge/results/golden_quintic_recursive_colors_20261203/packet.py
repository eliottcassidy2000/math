"""An exhaustive five-site permutation/tournament check, using the combinatorial objects."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod


ROOTS = tuple(range(5))
SYMMETRIC = tuple(permutations(ROOTS))
FULL = frozenset((i,j) for i in ROOTS for j in ROOTS if i != j)


def image(p, arcs):
    return frozenset((p[i],p[j]) for i,j in arcs)


def affine(a,b):
    return tuple((a*x+b) % 5 for x in ROOTS)


def compose(p,q):
    return tuple(p[x] for x in q)


def powers(p):
    result = [ROOTS]
    while True:
        step = compose(p,result[-1])
        if step == ROOTS:
            return result
        result.append(step)


def cycle_lengths(domain, action):
    left = set(domain)
    sizes = []
    while left:
        head = next(iter(left))
        point, size = head, 0
        while point in left:
            left.remove(point)
            size += 1
            point = action(point)
        assert point == head
        sizes.append(size)
    return sorted(sizes)


def check():
    translations = frozenset(affine(1,b) for b in ROOTS)
    choices = list(combinations(ROOTS,2))
    regular = set()
    for bits in product(range(2), repeat=len(choices)):
        arcs = frozenset((j,i) if flip else (i,j) for (i,j),flip in zip(choices,bits))
        if all(sum(x==i for x,y in arcs)==2 for i in ROOTS):
            regular.add(arcs)
    assert len(regular)==24
    subgroups = {frozenset(powers(p)) for p in SYMMETRIC if len(powers(p)) == 5}
    assert len(subgroups)==6
    decks = {p: frozenset(t for t in regular if all(image(g,t)==t for g in p)) for p in subgroups}
    assert all(len(deck)==4 for deck in decks.values())
    assert len(set.union(*(set(deck) for deck in decks.values())))==24
    deck = decks[translations]
    G = {affine(a,b) for a in range(1,5) for b in ROOTS}
    assert G == {p for p in SYMMETRIC if {image(p,t) for t in deck} == deck}
    assert all(len([p for p in SYMMETRIC if image(p,t)==t])==5 for t in regular)
    for t in deck:
        assert (t | frozenset((j,i) for i,j in t)) == FULL
        assert sum(all((x,y) in t for x,y in zip(p,p[1:])) for p in SYMMETRIC)==15
    pointed = tuple(product(deck,ROOTS))
    assert len({(image(g,pointed[0][0]),g[pointed[0][1]]) for g in G})==20
    seen = Counter()
    for a,b in product(range(1,5),ROOTS):
        g = affine(a,b)
        r = cycle_lengths(ROOTS,lambda x:g[x])
        u = cycle_lengths(deck,lambda t:image(g,t))
        m = cycle_lengths(pointed,lambda x:(image(g,x[0]),g[x[1]]))
        seen[tuple(r)] += 1
        assert m == [len(powers(g))]*(20//len(powers(g)))
        if 1 in r:
            assert u == r[1:]
        else:
            assert r == [5] and u == [1]*4
        # D_t(T)=product(1-T^d) over orbit lengths. Both sides below
        # have degree 24. Equality at 25 values verifies the polynomial identity.
        for z in range(2,27):
            det = lambda cycles:prod(1-z**d for d in cycles)
            assert det(m)*(1-z)**4 == det(u)*det(r)**4
    assert seen == {(1,1,1,1,1):1,(5,):4,(1,2,2):5,(1,4):10}
    print("24 regular tournaments, 6 packets of 4, one regular orbit of 20 pointed tournaments.")
    print("Root / gauge / pointed Euler determinant identity holds for all 20 affine permutations.")


if __name__ == "__main__":
    check()
