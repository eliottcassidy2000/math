#!/usr/bin/env python3
"""Finite certificate and witness generator for the octahedral nine bound."""
import argparse
from math import isqrt

CUTOFF = 336 * 512**3
BLOCKS = ((6,336,1156),(7,505,1833),(10,1381,2690))
GOOD = (1,2,3,5,6)

def O(a):
    return (2*a**3+a)//3

def F(a):
    return (a**3-a)//6

def floor_cubic(f,N):
    lo,hi=0,1
    while f(hi)<=N:
        hi*=2
    while lo+1<hi:
        m=(lo+hi)//2
        if f(m)<=N:
            lo=m
        else:
            hi=m
    return lo

def worst(f,N):
    a=floor_cubic(f,N)
    return max(N-f(a),f(a)-f(a-1)-1 if a else 0)

def all_layers(f,limit,budget,first):
    ds=[]
    a=first
    while f(a)<=limit:
        ds.append((a,f(a)))
        a+=1
    mask=(1<<(limit+1))-1
    layers=[1]
    for _ in range(budget):
        prev=layers[-1]
        bits=prev
        for _,v in ds:
            bits |= (prev << v) & mask
        layers.append(bits)
    return ds,layers,mask

def finite_certificate():
    a=worst(O,CUTOFF-1)
    b=worst(O,a)
    assert (a,b)==(33186804,268644)
    _,layers,mask=all_layers(O,b,7,1)
    assert layers[7]==mask
    misses=mask^layers[6]
    first_exact7=(misses&-misses).bit_length()-1
    return b,first_exact7,misses.bit_count()

def lift_oct(cap,c):
    """Retain the old exceptions at the next budget; rule out new ones."""
    a0=floor_cubic(O,cap+1)
    assert a0>=1 and O(a0)-O(a0-1)>c
    lo,hi=0,isqrt(cap//2)+1
    while lo+1<hi:
        a=(lo+hi)//2
        if 2*a*(a+1)<=cap and 2*a*(a-1)+1+c<=cap:
            lo=a
        else:
            hi=a
    assert O(lo+1)-1>cap
    return O(lo+1)-1

def seven_certificate():
    cap=34000000
    _,layers,mask=all_layers(O,cap,7,1)
    assert layers[7]==mask
    bad5,bad6=[mask^layers[k] for k in (5,6)]
    assert (bad5.bit_count(),bad5.bit_length()-1)==(180,11579)
    assert (bad6.bit_count(),bad6.bit_length()-1)==(12,309)
    six=lift_oct(cap,bad5.bit_length()-1)
    seven=lift_oct(six,bad6.bit_length()-1)
    assert (six,seven)==(46724940618,2380608731533743)
    return six,seven


def window_parameters(N):
    assert N>=CUTOFF
    n=512
    while 336*(2*n)**3<=N:
        n*=2
    k,_,_=next(row for row in BLOCKS if row[1]*n**3<=N<=row[2]*n**3)
    base=2*O(k*n)+6*O(n)
    mod=4*n
    t=0
    for j in range(mod.bit_length()-1):
        # Invert the octahedral polynomial one binary digit at a time.
        if (O(t)-(N-base)) % (2<<j):
            t+=1<<j
    assert 0<=t<mod and (N-base-O(t))%mod==0
    S=(N-base-O(t))//mod
    assert 4*k<=S<=k**3*n*n
    step=4 if k==7 else 2
    r=next(i for i in range(step) if (S-k*i*i)%8 in GOOD)
    x0=isqrt(S//k)
    x=x0-(x0-r)%step
    R=S-k*x*x
    assert 0<=x<=k*n and 0<R<=n*n and R%8 in GOOD
    return n,k,t,x,R

def squares3(R):
    for a in range(isqrt(R)+1):
        left=R-a*a
        b,c=0,isqrt(left)
        while b<=c:
            d=b*b+c*c-left
            if d==0:
                return a,b,c
            if d<0:
                b+=1
            else:
                c-=1
    raise AssertionError("three-squares theorem violated")

def layers_witness(ds,layers,N):
    out=[]
    # bytes avoids repeated large-int shifts when scanning membership.
    rows=[a.to_bytes((a.bit_length()+7)//8,'little') for a in layers]
    def at(row,r):
        return r>=0 and r//8<len(row) and row[r//8]>>(r%8)&1
    for row in rows[-2::-1]:
        if not at(row,N):
            a,v=next((a,v) for a,v in ds if at(row,N-v))
            N-=v
            out.append(a)
    assert N==0
    return out

def witness(N):
    if N>=CUTOFF:
        n,k,t,x,R=window_parameters(N)
        out=[t,k*n+x,k*n-x]
        for y in squares3(R):
            out.extend((n-y,n+y))
    else:
        out=[]
        M=N
        for _ in range(2):
            a=floor_cubic(O,M)
            out.append(a)
            M-=O(a)
        assert M<=268644
        ds,layers,_=all_layers(O,M,7,1)
        out+=layers_witness(ds,layers,M)
    out=tuple(a for a in out if a)
    assert len(out)<=9 and sum(map(O,out))==N
    return out

def tetra_certificate():
    L=10000000
    _,layers,mask=all_layers(F,L,5,2)
    assert layers[5]==mask
    bits=mask^layers[4]
    C=bits.bit_length()-1
    E=set()
    while bits:
        m=bits&-bits
        E.add(m.bit_length()-1)
        bits^=m
    assert (len(E),C)==(241,343867)
    first=floor_cubic(F,L+1)
    A=first
    while F(A+2)-F(A+1)-1<=L and F(A+1)-F(A)+C<=L:
        A+=1
    assert (first,A)==(391,4395)
    assert F(A+1)-F(A)-1<=L and F(A)-F(A-1)+C<=L
    count=0
    for a in range(first,A+1):
        d=F(a)-F(a-1)
        if d>C:
            break
        for r in E:
            if r+d in E:
                dd=F(a)-F(a-2)
                assert r+dd<=L and r+dd not in E
                count+=1
    assert count==13
    assert F(A+1)-1==14158647789
    return F(A+1)-1,count


def tetra_beam(N,L=64):
    """Check two top-index beams against exact membership in three tetrahedra."""
    a=floor_cubic(F,N)
    probes=[]
    for x in range(max(1,a-L+1),a+1):
        R=N-F(x)
        b=floor_cubic(F,R)
        for y in range(max(1,b-L+1),b+1):
            probes.append((x,y,R-F(y)))
    limit=max(r for x,y,r in probes)
    ds,layers,_=all_layers(F,limit,3,2)
    row=layers[3].to_bytes((limit+8)//8,'little')
    return [(x,y,r) for x,y,r in probes if row[r//8]>>(r%8)&1]

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--oct',type=int)
    parser.add_argument('--tet-limit',type=int,default=0)
    parser.add_argument('--tet-beam',type=int)
    parser.add_argument('--oct-limit',type=int,default=0)
    parser.add_argument('--seven-certificate',action='store_true')
    parser.add_argument('--tetra-certificate',action='store_true')
    parser.add_argument('--width',type=int,default=4)
    args=parser.parse_args()
    if args.tetra_certificate:
        print('tetrahedral cutoff and two-step misses:',tetra_certificate())
    elif args.seven_certificate:
        print('six and seven cutoffs:',seven_certificate())
    elif args.oct is not None:
        print(witness(args.oct))
    elif args.tet_beam is not None:
        print(tetra_beam(args.tet_beam,args.width))
    elif args.oct_limit:
        _,layers,mask=all_layers(O,args.oct_limit,7,1)
        assert layers[7]==mask
        misses=mask^layers[6]
        print('octahedral:',args.oct_limit,[i for i in range(misses.bit_length()) if misses>>i&1])
    elif args.tet_limit:
        _,layers,mask=all_layers(F,args.tet_limit,5,2)
        assert layers[5]==mask
        misses=mask^layers[4]
        print("tetrahedral:",args.tet_limit,misses.bit_count(),misses.bit_length()-1)
    else:
        print("octahedral seed:",finite_certificate())
        assert not tetra_beam(106657,4) and tetra_beam(106657,5)
        assert sum(map(F,(82,40,7,29)))==106657
        for N in (0,1,3000,CUTOFF-1,CUTOFF,CUTOFF+1,1156*512**3,1156*512**3+1,10**12+1):
            print(N,witness(N))
