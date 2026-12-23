"""Small exact and large numerical tests of the two-scale flip coefficients."""
from itertools import product
from random import Random
from chan_pak_two_apex_23_61 import transfer


def count(u, v):
    return transfer(tuple(2*a+b for a,b in zip(u,v)))[0]


def mixed(v,i,j):
    w=[0]*len(v)
    h=count(w,v)
    w[i]=1
    a=count(w,v)
    w[j]=1
    c=count(w,v)
    w[i]=0
    return a+count(w,v)-h-c


def decomposition(v,i,j):
    """Count six classes of backward assignments and two forward with two orders."""
    d=i-j
    n=len(v)
    L=sum(v[t] << (j-1-t) for t in range(j))
    R=sum((1-v[t]) << (t-1-i) for t in range(i+1,n))
    for prev,next_ in [(i,j),(j,i)]:
        for bfirst in (0,1):
            keys=[0]*5
            options=[[a for a in range(3)
                      if ((a!=bfirst and t!=prev) or (a==bfirst and t<=prev))
                      and ((a!=bfirst+1 and t!=next_) or (a==bfirst+1 and t>=next_))]
                     for t in range(n)]
            for assignment in product(*options):
                a=[t for t,k in enumerate(assignment) if k==2-bfirst]
                b=[t for t,k in enumerate(assignment) if k==1-bfirst]
                if (a and not v[a[0]]) or (b and v[b[-1]]):
                    continue
                p=a and a[0]<j
                q=b and b[-1]>i
                keys[4]+=1
                if p and q:
                    keys[0]+=1
                elif p and b and j<b[-1]<i:
                    keys[1]+=1
                elif q and a and j<a[0]<i:
                    keys[2]+=1
            if prev==i:
                assert keys[0]==L*R*3**(d-1)
                assert keys[1]==L*sum((1-v[i-h])*2**(h-1)*3**(d-h-1) for h in range(1,d))
                assert keys[2]==R*sum(v[j+h]*2**(h-1)*3**(d-h-1) for h in range(1,d))
            else:
                assert keys[0]==L*R
            yield keys[4]


def remainder(v,i,d):
    x=v[:i][::-1]
    L=sum(b<<t for t,b in enumerate(x))
    R=sum((1-v[t])<<(t-1-i) for t in range(i+1,len(v)))
    D=2**d
    g=3**(d-1)
    h=-x[d-1]*g*D + sum((2**t*3**(d-1-t)*D-g*2**(d-t))*x[d-1-t]
                       for t in range(1,d))
    main=2*L*R*(g+1) + R*h
    error=abs(mixed(v,i,i-d)*D-main)
    return error/((L+R)*D*D+3**d*(L+D))


def check():
    assert count((0,0,1,0),(1,0,0,1))==23
    assert count((0,0,1,0),(1,1,0,1))==25
    for n in range(2,7):
        for v in product((0,1),repeat=n):
            for i in range(1,n):
                for j in range(i):
                    assert mixed(v,i,j)==sum(decomposition(v,i,j))
    print('Mixed and gap counts agree through width six')
    rng=Random(1021)
    res=[]
    for n in (8,16,32,64,128):
        for _ in range(30):
            v=[rng.randrange(2) for _ in range(n)]
            i=rng.randrange(1,n)
            d=rng.randrange(1,i+1)
            res.append(remainder(v,i,d))
    print('Largest error divided by stated scale in 150 tests',max(res))
    assert max(res)<20


if __name__=='__main__':
    check()
