"""Corrected triple collisions, shifted Nim tests, constrained prime scalar."""
from functools import reduce
from itertools import product
from operator import xor
from chan_pak_two_apex_23_61 import transfer

PAIRS = [tuple(tuple(map(int,s)) for s in row.split()) for row in """13 32
1231 2312
3201 3220
11302 30112
03330 20132
01101212 20022102
10012220 10130102
101321003 102110203
102022111 102120031""".splitlines()]


def weight(w):
    return tuple(sum(bool(x & j) for x in w) for j in (2,1))


def nim(w,d=0):
    return tuple(reduce(xor,(i+d for i,x in enumerate(w,1) if x&j),0)
                 for j in (2,1))


def legal(w):
    return not any(x & y for x,y in zip(w,w[1:]))


def verify():
    coll = set()
    for x,y in PAIRS:
        coeff = transfer(x)[1:]
        assert coeff[2] > 0 and coeff == transfer(y)[1:]
        assert not (legal(x) and legal(y))
        for d in range(4):
            du,dv = [i ^ j for i,j in zip(nim(x,d),nim(y,d))]
            assert du % 4 or dv % 4
            if weight(x)==weight(y):
                assert du & 2
        for d in range(15-len(x)):
            r = 14-len(x)-d
            pair = tuple((0,)*d+a+(0,)*r for a in (x,y))
            assert transfer(pair[0])[1:] == transfer(pair[1])[1:]
            coll.add(pair)
    assert len(coll) == 81
    assert len(coll)+(2**13-1)+26 == 8298
    assert [i for i,(x,y) in enumerate(PAIRS) if weight(x)==weight(y)] == [3,8]
    print('Positive third coefficient pairs',len(coll))
    for n in range(1,12):
        allowed=[x for x in product((0,1),repeat=n) if legal(x)]
        seen={}
        got=[]
        for u,v in product(allowed,repeat=2):
            if not (u[0] or v[0]) or not any(v):
                continue
            w=tuple(2*a+b for a,b in zip(u,v))
            _,a,b,c=transfer(w)
            key=weight(w),nim(w),a+2*b+3*c
            if key in seen:
                got.append((seen[key],w,key))
            seen[key]=w
        if n <= 10:
            assert sorted(z[-1][-1] for z in got)=={7:[801],10:[34637]}.get(n,[])
    x,y = (tuple(map(int,s)) for s in ("10201021003","10210020103"))
    assert weight(x)==weight(y)==(3,4) and nim(x)==nim(y)==(15,7)
    assert legal(x) and legal(y)
    p=55103
    assert all(p%d for d in range(2,236))
    for w,z in [(x,(1313,-28536,36954)), (y,(2133,-31250,38490))]:
        assert transfer(w)[1:]==z
        assert z[0]+2*z[1]+3*z[2]==p
    print("Prime collision",p)


if __name__=='__main__':
    verify()
