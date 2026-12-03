"""Unit edges, common-centered drifts, positive phases, and consecutive marked heights."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from math import isqrt


def F(x):
    return (x**3-x)//6


def phases(c,u,v):
    states = []
    start = u,v
    for _ in range(3):
        assert (u-v)%2==0
        row = tuple(sorted((c-u,c+u,3*c-v,3*c+v)))
        assert min(row)>=2
        states.append(row)
        u,v = (-u-3*v)//2,(u-v)//2
    assert (u,v)==start and len(set(states))==3
    assert len({sum(map(F,row)) for row in states})==1
    return states


def gap(before,after):
    assert sum(map(F,after))-sum(map(F,before))==1


def conics():
    for u in range(4,301,2):
        if u%5 not in (1,4) or u%3==0:
            continue
        c = (2*u*u+3)//5
        v = (c-1)//3
        phases(c,u,v)
        before = (c-u,c+u,3*c-v,3*c+v)
        after = (c-u-2,c+u-2,3*c-v-1,3*c+v+1)
        assert min(after)>=(1 if u==4 else 2)
        gap(before,after)
    A,B = 17,33
    for _ in range(12):
        assert 11*A*A-5*B*B == -2266 and A%4==B%4==1
        x,z = (A-11)//2,(B+5)//2
        c = (x+11)//2
        u,v = 11-c,3*c-z
        phases(c,u,v)
        kept = 3*c+v
        gap((x,11,z,kept),(x+11,14,z-5,kept))
        A,B = 89*A+60*B,132*A+89*B
    print('Radius-two family through 5988 and twelve Pell bridges preserving the second mark checked.')


def handoff():
    for j in range(1,25):
        w = 72*j+1
        c = (w*(w+1)//2-1)//36
        lower = phases(c,8,4)[0]
        upper = phases(c,8,2)[0]
        gap(lower+(w,),upper+(w+1,))
        assert {c-8,c+8}.issubset(set(lower)&set(upper))
    print('Both ends rotatable with a changed singleton and a common pair: 24 test parameters.')


def census(slots,cap,allow_zero):
    i = 2
    while F(i)<=cap:
        i+=1
    result = defaultdict(list)
    for row in combinations_with_replacement(range(1 if allow_zero else 2,i),slots):
        h = sum(map(F,row))
        if h<=cap:
            result[h].append(row)
    return result


def null_basis(rows):
    m = [[Fraction(a) for a in row] for row in rows]
    pivots = []
    for col in range(4):
        r = len(pivots)
        i = next((i for i in range(r,len(m)) if m[i][col]),None)
        if i is None:
            continue
        m[r],m[i] = m[i],m[r]
        pivot = m[r][col]
        m[r] = [x/pivot for x in m[r]]
        for i in range(len(m)):
            if i!=r:
                v = m[i][col]
                m[i] = [x-v*y for x,y in zip(m[i],m[r])]
        pivots.append(col)
    assert len(pivots)==2
    basis = []
    for free in sorted(set(range(4))-set(pivots)):
        h = [Fraction(0)]*4
        h[free] = 1
        for i,col in enumerate(pivots):
            h[col] = -m[i][free]
        basis.append(h)
    return basis


def isotropic_directions(a,b,c):
    # Projective solutions to a*s²+b*s*t+c*t²=0 over Q.
    assert any((a,b,c))
    if not a:
        yield 1,0
        if b:
            yield -c,b
        return
    discr = b*b-4*a*c
    if discr<0:
        return
    num,den = isqrt(discr.numerator),isqrt(discr.denominator)
    root = Fraction(num,den)
    if root*root==discr:
        for z in {-root,root}:
            yield -b+z,2*a


def test_drift(xs,ys):
    cases=0
    for x in xs:
        for end in ys:
            for y in set(permutations(end)):
                delta = [b-a for a,b in zip(x,y)]
                e,f = null_basis([[-3,-3,1,1],
                                  [b*(2*a+b) for a,b in zip(x,delta)]])
                def bilinear(p,q):
                    return sum(d*m*n for d,m,n in zip(delta,p,q))
                for s,t in isotropic_directions(bilinear(e,e),2*bilinear(e,f),bilinear(f,f)):
                    h = [s*a+t*b for a,b in zip(e,f)]
                    assert min(h)<0<max(h), (x,y,h)
                cases+=1
    assert cases==264
    print('No unbounded constant-displacement affine ray at the base across',cases,'matchings.')


def window():
    full = census(4,3463,False)
    assert all(full[h] for h in range(3264,3463))
    padded = census(4,3463,True)
    assert not padded[3263] and not padded[3463]
    for forced in (False,True):
        costs = {row:0 for row in full[3264]}
        for h in range(3265,3463):
            rows=full[h]
            if forced and h==3388:
                rows=[(3,11,19,23)]
            if forced and h==3389:
                rows=[(14,14,14,23)]
            costs={r:min(max(old,max(abs(a-b) for a,b in zip(s,r))) for s,old in costs.items())
                   for r in rows}
        assert min(costs.values())==11
    three = census(3,1367,False)
    assert all(three[h] for h in (1364,1365,1366))
    short = census(3,1367,True)
    assert not short[1363] and not short[1367]
    test_drift(phases(7,1,3), padded[3389])
    print('Maximal window at mark 25: [5864,6062], optimal index radius 11.')
    print('Maximal window at marks 23,25: [5988,5990].')


def stripe_alignment():
    assert (1414+isqrt(5*1414**2))//2==2287
    word='C'
    while len(word)<5990:
        word=''.join({'A':'B','B':'CA','C':'CA'}[x] for x in word)
    assert word[5987:5990]=='BCA'
    for k in range(1,8):
        modulus=23**k
        j=6*modulus
        u,c,v=30*j+4,360*j*j+96*j+7,120*j*j+32*j+2
        rows=phases(c,-u,v)
        assert (sum(map(F,rows[0]))+F(25)-5988)%modulus==0
        for phase,(x,y) in zip((-1,-7,5),[(-u,v),((u-3*v)//2,(-u-v)//2),
                                            ((u+3*v)//2,(u-v)//2)]):
            assert (6*(x+2*y)-7*(phase+1))%modulus==0
    print('5988 reads B; the 23-adic phase and height controls pass through 23^7.')


if __name__=='__main__':
    window()
    stripe_alignment()
    conics()
    handoff()
