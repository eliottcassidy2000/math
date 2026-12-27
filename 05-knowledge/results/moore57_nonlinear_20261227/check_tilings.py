"""Exact K4 edge-cube sections, carrier designs and path atlas."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

E = tuple(combinations(range(4), 2))
V = [(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)]
B = [tuple((a-b)//2 for a,b in zip(V[i],V[j])) for i,j in E]
S = [tuple(k*x for x in v) for k,v in zip((1,-1,1,1,-1,1), reversed(B))]
TRIPLES = set(map(frozenset, combinations(range(6),3)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))


def coefficients(F):
    result = [0]*4
    for bits in product((0,1), repeat=3):
        result[sum(bits)] += det(*[(B,S)[x][i] for i,x in zip(sorted(F),bits)])
    sign = 1 if next(x for x in result if x) > 0 else -1
    return tuple(x*sign for x in result)


def kind(F):
    deg = sorted(sum(i in E[e] for e in F) for i in range(4))
    return {(1,1,1,3): 'star', (0,2,2,2): 'triangle', (1,1,2,2): 'path'}[tuple(deg)]


def section(t):
    # Solve all signed triples by Cramer's rule and retain their full active sets.
    M = [tuple(x+t*y for x,y in zip(b,s)) for b,s in zip(B,S)]
    vertices = {}
    for F in TRIPLES:
        rows = [M[i] for i in sorted(F)]
        d = det(*rows)
        assert d
        for signs in product((-2,2), repeat=3):
            cols = list(zip(*rows))
            x = tuple(det(*(cols[:i]+[signs]+cols[i+1:]))/d for i in range(3))
            values = tuple(dot(m,x) for m in M)
            if max(map(abs,values)) <= 2:
                vertices[x] = {i: int(a/2) for i,a in enumerate(values) if abs(a)==2}
                assert frozenset(vertices[x]) == F
    assert len(vertices)==20
    blocks = {frozenset(F) for F in vertices.values()}
    assert len(blocks)==10
    assert all(sum(set(p)<=F for F in blocks)==2 for p in combinations(range(6),2))
    links = {F: {G for G in blocks if len(F&G)==2} for F in blocks}
    for F in blocks:
        assert len(links[F])==3
        for G in blocks-{F}:
            assert len(links[F]&links[G])==int(G not in links[F])
    label = {F: next(i for i in range(4) if all(i in E[e] for e in F))
             for F in blocks if kind(F)=='star'}
    sites = {F:E.index(tuple(sorted(label[G] for G in links[F] if G in label)))
             for F in blocks if kind(F)=='path'}
    assert set(sites.values())==set(range(6))
    atlas = set()
    for j in range(6):
        face = {frozenset(F) for F in vertices.values() if F.get(j)==1}
        assert len(face)==5
        path = frozenset(sites[F] for F in face if F in sites)
        assert kind(path)=='path'
        middle = next(F for F in face if sites.get(F)==j)
        assert path==frozenset({j}.union(set(range(6))-set(middle)-{5-j}))
        atlas.add(path)
    assert len(atlas)==6
    return blocks, atlas


def main():
    rows = list(zip(*B))+list(zip(*S))
    assert all(dot(a,b)==4*(i==j) for i,a in enumerate(rows) for j,b in enumerate(rows))
    shell = Counter(tuple(dot(r,s)//2 for r in rows[:3]) for s in product((-1,1),repeat=6))
    assert Counter((dot(x,x),n) for x,n in shell.items()) == {(5,1):24,(3,2):8,(1,4):6}
    pos, A = section(Fraction(1,3))
    neg, D = section(Fraction(-1,3))
    assert A|D=={F for F in TRIPLES if kind(F)=='path'}
    assert {F for F in neg if kind(F)=='path'}==A
    assert {F for F in pos if kind(F)=='path'}==D
    assert {frozenset(5-e for e in F) for F in neg}=={frozenset(set(range(6))-F) for F in pos}
    for F in TRIPLES:
        target = {'star':(2,0,6,0), 'triangle':(0,6,0,2),
                  'path':(2,2,-2,-2) if F in pos else (2,-2,-2,2)}
        assert coefficients(F)==target[kind(F)]
    print("64 corner reports, 20 determinant polynomials, two rational sections,")
    print("two complementary designs and 6+6 facial path labels passed.")


if __name__=="__main__":
    main()
