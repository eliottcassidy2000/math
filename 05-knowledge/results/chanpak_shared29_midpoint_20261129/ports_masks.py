"""All 64 marked apex masks with arbitrary right receivers of selected heights."""
from collections import Counter
from math import isqrt
from ports import CORES, PERFECT, attach, bank, g, profile
from ports_grammar import inverse


def max_root(a,b,c,n):
    """Largest integer in the upper branch solving a*x*x+b*x+c <= n."""
    disc=b*b+4*a*(n-c)
    if disc<0:return None
    return (isqrt(disc)-b)//(2*a)


def branches(F,G,j,t,e,b,target):
    h,f,p,q0,s,t0,k0=F
    _,_,dp,dq,ds,dt,dk=(y-x for x,y in zip(F,G))
    if not dp and not dq:
        assert ds==dt==dk==0
        return
    assert dp
    m=abs(dp)
    sign=1 if dp>0 else -1
    a=-sign*j*dq
    c=sign*(2*e-j*dk-ds*t-j*dt*b)
    if a==0:
        # For the only such marked rows (1 and 62) a positive-height
        # nontransitive receiver has no nonnegative integral q.
        assert j>1 and (c<0 or c%m)
        return
    low0=m*(j*(k0-h)+s*t+j*t0*b)
    if a>0:
        A=f*a
        B=f*c+m*j*q0+p*a
        C=low0+p*c
        H=m*(target-e)
        upper_x=max_root(A,B,C,H)
        if upper_x is None:return
        cut=max_root(A,B+m*h*j+h*a,C+h*c+m*h*(j-t),H-1)
        lower_x=max(1,(-c+a-1)//a,cut+1 if cut is not None else 0)
    else:
        lower_x,upper_x=1,c//(-a)
    for x in range(lower_x+(b-lower_x)%2,upper_x+1,2):
        num=a*x+c
        if num<0 or num%m:continue
        q=num//m
        H=target-e
        rem=H-(j*(k0-h)+p*q+s*t+(f*q+j*q0)*x+j*t0*b+h*j*(g(x)-1))
        if rem%h:continue
        k=rem//h
        if k%2==1 and max(1,j-t)<=k<=q+j-t:
            yield x,q,t,k


def all_masks(heights,target,positive_witness=False):
    cores=[[profile(attach(R,u,0,0,0,0)) for R in CORES] for u in range(64)]
    divisors={s for j in heights for s in range(3,j+1,2) if j%s==0}
    profiles=bank(divisors)
    # Allowed residual heights are arbitrary divisors of starting heights.
    attainable = {1}
    for j in sorted(divisors):
        if any(j%s==0 and j//s in attainable for s in profiles):
            attainable.add(j)
    starts,fits=inverse(profiles,attainable)
    counts=Counter()
    hits=[]
    for u,(F,G) in enumerate(cores):
        for j in heights & attainable:
            for t in starts(j):
                for e in (-1,1):
                    for b in (0,1):
                        for x,q,t,k in branches(F,G,j,t,e,b,target):
                            counts[j]+=1
                            if fits(j,q,t,k):hits.append((u,j,e,x,q,t,k))
    print('midpoint',target,'candidates by height',sorted(counts.items()),
          'total',sum(counts.values()),'solutions',hits)
    if positive_witness:
        assert (17,29,1,184,2653,9,1907) in hits
    return hits


if __name__=='__main__':
    all_masks({29},157955734,True)
    assert not all_masks(set(range(3,74,2)),PERFECT)
