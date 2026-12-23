"""Finite certificates for the dyadic projection and the residual mod-four edit."""
from functools import reduce
from itertools import product
from chan_pak_odd_conductor import AREA, DIAG, EMPTY, coeff, ext, area, diagonal


def row(v,x):
    return tuple(i%4 for i in ext(v,x))


def col(v,x):
    """Column action of a single site modulo 4."""
    return tuple((v[o+6*(a//2)+j%6]+
                  (v[o+6*(j//6)+2+2*(a%2)+j%2] if j%6>=2 or a//2 else 0)+
                  (v[o+(j|1)] if j%2 or a%2 else 0))%4
                 for o,a in ((0,x),(12,x//2+2*(x%2))) for j in range(12))


def closure(seeds,alph,step):
    states = set(seeds)
    work = list(states)
    while work:
        w = work.pop()
        for i in alph:
            v = step(w,i)
            if v not in states:
                states.add(v)
                work.append(v)
    return states


def mod4():
    for i in range(24):
        v = tuple(int(i==j) for j in range(24))
        for a in range(4):
            assert row(row(row(row(row(row(v,0),0),0),0),0),0)==row(row(v,0),0)
            assert col(v,a)==tuple(row(tuple(int(k==j) for k in range(24)),a)[i] for j in range(24))
    seeds = [tuple(i%4 for i in src) for src in (AREA,DIAG)]
    rows = closure(seeds,range(4),row)
    f = tuple(int(i in (0,1,2,3,14,15)) for i in range(24))
    tails = closure([col(f,0)],range(2),col)
    print('closures',len(rows),len(tails))
    assert (len(rows),len(tails))==(65536,33)
    rows = {reduce(row,(0,)*4,v) for v in rows}
    tails = {reduce(col,(0,)*2,v) for v in tails}
    print('boundary sets',len(rows),len(tails))
    assert (len(rows),len(tails))==(4096,8)
    patterns = [w for w in product(range(4),repeat=2) if area(w)==diagonal(w)==0]
    assert len(patterns)==7
    for v in rows:
        ys = [reduce(row,w,v) for w in patterns]
        for t in tails:
            assert {sum(a*b for a,b in zip(y,t))%4 for y in ys}=={1,3}
    print(len(patterns),'common controls')


def mod8():
    # Z^5 and every later power depend only on the exponent mod 8.
    for j in range(24):
        v = tuple(int(i==j) for i in range(24))
        a = reduce(ext,(0,)*5,v)
        assert all((x-y)%8==0 for x,y in zip(a,reduce(ext,(0,)*8,a)))
    # Test every weak order of the four selected group indices.
    n = 0
    for i,j,k,l in product(range(4),repeat=4):
        if set((i,j,k,l))!=set(range(max(i,j,k,l)+1)):
            continue
        x,y = (1+16*i,2+16*j),(3+16*k,4+16*l)
        a = coeff(EMPTY,52,x,y)
        b = 4*((i==j and k==l)+(i==l and j==k)+(i==j==k==l))
        assert (a-b)%8==0
        n += 1
    print('weak orders',n)


def mm(x,y,m):
    return [[sum(a*b for a,b in zip(v,w))%m for w in zip(*y)] for v in x]


def mp(a,e,m):
    if e==1:
        return a
    b=mp(a,e//2,m)
    r=mm(b,b,m)
    return mm(r,a,m) if e%2 else r


def projection():
    rows=[tuple(int(i==j) for i in range(24)) for j in range(24)]
    for h,L in ((105,12),(365,36)):
        m = 4*h
        base = [reduce(ext,(0,)*L,v) for v in rows]
        for w in product(range(4),repeat=2):
            if area(w) or diagonal(w):
                continue
            a=[tuple(x%m for x in reduce(ext,(0,)*L+w+(0,)*(L-2),v)) for v in rows]
            b=mp(a,h,m)
            for i,j in product(range(24),repeat=2):
                assert (b[i][j]-base[i][j])%h==0 and (b[i][j]-a[i][j])%4==0
        print('ordinary height, period, length',h,L,2*L*h)


if __name__=='__main__':
    mod8()
    mod4()
    projection()
