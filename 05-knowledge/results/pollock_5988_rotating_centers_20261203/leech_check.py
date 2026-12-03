"""Verify the projective edit transports and the two-center infinite-family examples."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import isqrt


def tetra(x):
    return (x**3-x)//6


def maps():
    squares = {x*x % 23 for x in range(1,23)}
    for pivot in range(4):
        for tail in product(range(23), repeat=3-pivot):
            matrix = (0,)*pivot+(1,)+tail
            a,b,c,d = matrix
            if (a*d-b*c)%23 in squares:
                yield matrix


def image(matrix, x):
    a,b,c,d = matrix
    num,den = (a,c) if x==23 else (a*x+b,c*x+d)
    return num*pow(den,-1,23)%23 if den%23 else 23


def code_model():
    squares = {x*x % 23 for x in range(1,23)}
    words = {0}
    generators = []
    for a in range(23):
        w = (1<<23) | sum(1<<((x+a)%23) for x in squares)
        if w not in words:
            generators.append(w)
            words |= {v^w for v in words}
    assert Counter(v.bit_count() for v in words)=={0:1,8:759,12:2576,16:759,24:1}
    return words, [[i for i in range(24) if w>>i&1] for w in generators]


def integer_roots(a,b,c):
    if not a:
        assert b or c
        return {-c//b} if b and c%b==0 else set()
    discriminant = b*b-4*a*c
    if discriminant<0 or isqrt(discriminant)**2!=discriminant:
        return set()
    root = isqrt(discriminant)
    return {n//(2*a) for n in (-b-root,-b+root) if n%(2*a)==0}


def census():
    base = (3,11,19,14)
    words,gens = code_model()
    tetrad = sum(1<<i for i in base)
    complements = [w^tetrad for w in words if w.bit_count()==8 and w&tetrad==tetrad]
    assert len(complements)==5 and sum(complements) + tetrad == 2**24-1
    direct,affine = [],set()
    residue_hits = total = 0
    for m in maps():
        total+=1
        perm = [image(m,x) for x in range(24)]
        assert all(sum(1<<perm[i] for i in support) in words for support in gens)
        short = [perm[i] for i in base]
        if 23 in short:
            continue
        q = [x or 23 for x in short]
        if min(q)>=2 and max(q)<=22:
            gap = 3*tetra(q[3])-sum(map(tetra,q[:3]))
            residue_hits += gap%23==1
            if gap==1:
                direct.append((m,tuple(q)))
        for scale in (1,-1,2,-2,3,-3,6,-6):
            rows = [scale*z for z in q]
            y = rows[-1]
            A = 3*y-sum(rows[:3])
            B = 3*y*y-sum(z*z for z in rows[:3])
            gap = 3*tetra(y)-sum(map(tetra,rows[:3]))
            for t in integer_roots(A,B,2*(gap-1)):
                if min(rows)+t>=2:
                    affine.add(tuple(sorted(z+t for z in rows[:3]))+(y+t,))
    assert total==6072 and residue_hits==144
    assert set(direct)=={((1,0,0,1),(3,11,19,14)), ((1,6,12,12),(16,22,14,18))}
    assert len(affine)==9
    assert all(3*tetra(q[-1])-sum(map(tetra,q[:3]))==1 for q in affine)
    print('Projective permutations:',total,'modular hits:',residue_hits,'exact transports:',direct)
    print('All integral affine lifts:',sorted(affine))


def phases(s):
    c = s*s+2
    d = 4*c//3
    u,v = Fraction(s),Fraction(-c-6,3)
    old = (u,v)
    layouts = []
    for _ in range(3):
        pack = [c-u,c+u,d-v,d+v]
        assert min(pack)>=2 and all(z.denominator==1 for z in pack)
        layouts.append(tuple(sorted(map(int,pack))))
        u,v = -u/2-v,3*u/4-v/2
    p = 5*c//3+2
    assert (u,v)==old and len(set(layouts))==3
    assert all(sum(map(tetra,q))+1 == 3*tetra(c)+tetra(p) for q in layouts)
    return layouts


if __name__=='__main__':
    census()
    attainable = {sum(map(tetra,rows)) for rows in combinations_with_replacement(range(1,21),3)}
    assert [n in attainable for n in range(1363,1368)] == [False,True,True,True,False]
    assert tetra(21)>1367 and sum(map(tetra,(2,6,20)))==1366
    assert sum(map(tetra,(5,17,95)))==3*tetra(66)+1
    for s in range(2,1001):
        y = s*s+2
        first = sum(map(tetra,(y-s,y+s,y-2,y-2)))
        assert 3*tetra(y)+tetra(y-2)==first+1
        assert 3*tetra(y-1)+tetra(y+1)==first+2
    for s in range(4,1001,4):
        if s%3:
            phases(s)
    print('At s=4 the four-row phase diagrams are',phases(4))
