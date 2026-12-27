"""Exact checks of two projected digits, the Fermat chain, and an omitted lift."""
from pathlib import Path


def step(v, m):
    a,b = v
    inv = pow(20,-1,m)
    return ((25*a-225*b)*inv%m,(-a+25*b)*inv%m)


def state(k, m, seed):
    for _ in range(k):
        seed = step(seed, m)
    return seed


for m,period in [(63,18),(71,35)]:
    assert min(i for i in range(1,100) if all(state(i,m,v)==v
               for v in [(0,1),(1,0)])) == period
    for k in range(period):
        a,b = state(k,m,(m-1,0))
        assert (a-15*b+pow(2,k,m))%m == 0
assert (2**32+1)==641*6700417
for j in range(1,7):
    k=2**j
    a,b=state(k,63,(62,0))
    print("Fermat exponent",k,"mark",(a,b),"height mod 63",(1-a+15*b)%63)

M=4473
missing=set()
counts={}
for line in Path(__file__).with_name("plane.out").read_text().splitlines():
    if line.startswith("missing"):
        missing.add(tuple(map(int,line.split()[1:])))
    else:
        m,k,n,t=map(int,line.split())
        counts[m,k]=n,t
assert counts[M,29]==(M*M-48,M*M//3)
assert counts[M,30]==(M*M,M*M//3)
assert len(missing)==48 and (1088,111) in missing
assert counts[63,19]==(63**2,63**2//3) and counts[71,16]==(71**2,71**2)


def shifts(start, stop):
    seen={(0,0):0}
    u,v=state(start,M,(M-2,0))
    for i in range(start,stop):
        seen.update({((a+u)%M,(b+v)%M):w+(1<<i) for (a,b),w in seen.items()})
        u,v=step((u,v),M)
    return seen


def recover(bits, targets):
    left=shifts(0,15)
    right=shifts(15,bits)
    for a,b in targets:
        w=next((z+right[((a-i)%M,(b-j)%M)] for (i,j),z in left.items()
                if ((a-i)%M,(b-j)%M) in right),None)
        if w is None:
            assert (a,b) in missing and bits==29
        else:
            s=f"{w:0{bits}b}"
            x,y=0,0
            for digit in s:
                x,y=step((x,y),M)
                x=(x-2*int(digit))%M
            assert (x,y)==(a,b)
            assert (a-15*b+2*w)%M==0
            assert (a+15*b+pow(2,2-bits,M)*int(s[::-1],2))%M==0
        print(bits,(a,b),w)


recover(29,[(1088,111+j*M//3) for j in range(3)])
recover(30,[(1088,111)])
