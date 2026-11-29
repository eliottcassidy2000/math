"""Exact inverse for a physical wing-bit toggle at arbitrary binary depth."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt
from ports import PERFECT,attach,paths,profile,reflection_seeds,schema,tournament
from neutral_flip import candidate,progressions
from replay_independent import value


def reverse(x,m):
    r=0
    for _ in range(m):
        r=2*r+(x&1)
        x//=2
    return r


@lru_cache(None)
def tracked(nmask):
    rows=tournament(nmask,6,schema(6)[0])
    return [profile(attach(rows,u,0,0,0,0)) for u in range(64)]


def inverse_ray(Z,H,d):
    """Recover all nonnegative X,Y and bit positions with H at the bit-zero end."""
    h,f,p,q,s,t,k=Z
    near=isqrt(H//(2*h))
    for z in range(max(0,near-60),near+61):
        zz=z+(z%2)
        num=h*zz+d-t-q
        if num>=0 and num%f==0:
            x,y=2*z,num//f
            if value(x,y,Z)==H:
                assert value(x+1,y,Z)==H+d
                yield x,y,0
        m=1
        while (M:=1<<m)<=31*(z+1):
            lo=(d+h*(zz-M)-M*q+f*M-1)//(f*M)
            hi=(d+h*zz-M*q)//(f*M)
            for y in range(max(0,lo),hi+1):
                A=f*y+q
                if A==0 or (M*A-d)%h:continue
                index=(M*A-d)//h+M-zz
                for w in (index-1,index):
                    if not (0<=w<M and w+(w%2)==index):continue
                    v=reverse(w,m)
                    x=2*M*z+v
                    if value(x,y,Z)==H:
                        assert value(x+M,y,Z)==H+d
                        yield x,y,m
            m+=1


def core_inversions(a,b,E):
    dp,dq,ds,dt,dk=[v-u for u,v in zip(a[2:],b[2:])]
    assert dp>0 and dq<0
    for xb,yb,e in product((0,1),(0,1),(-1,1)):
        c=2*e-(dk+dq*xb+dp*yb+dt*xb+ds*yb)
        for x,y,dx,dy in progressions(2*dq,2*dp,c):
            X,Y=xb+2*x,yb+2*y
            cand=candidate(a,E-e,X,Y,2*dx,2*dy)
            if cand is not None and value(*cand,a)==E-e:
                assert value(*cand,b)==E+e
                yield cand,e


def enumerate_target(target):
    wing,core=[],[]
    for mask in (43,50):
        profiles=tracked(mask)
        for u,Z in enumerate(profiles):
            h,f,p,q,s,t,k=Z
            for side,read in (('left',Z),('right',(h,f,q,p,t,s,k))):
                for e in (-1,1):
                    for x,y,m in inverse_ray(read,target-e,2*e):
                        wing.append((mask,u,side,e,x,y,m))
            for i in range(6):
                if u>>i&1:continue
                for xy,e in core_inversions(Z,profiles[u^(1<<i)],target):
                    core.append((mask,u,i,e,*xy))
    print('midpoint',target,'wing solutions',wing,'core-contact solutions',core)
    return wing,core


def main():
    A,B,*_=reflection_seeds()
    assert A[:-1]==B[:-1]
    for y in (16,45):
        n=(320*y+100)//29
        for z in [n-1,n]:
            x=2*z
            hs=[value(v,y,Z) for Z in (A,B) for v in (x,x+1)]
            print('common addresses',x,y,'four-odd window',hs)
            assert hs==list(range(hs[0],hs[0]+8,2))
    C,D=reflection_seeds()[2:]
    small=sorted(value(x,4,Z) for Z in (C,D) for x in (405,407))
    assert small==[603189,603191,603193,603195]
    print('nineteen-site window', small)
    for old_mask,contact,expected in ((43,6,[603191,603189]),(50,12,[603195,603193])):
        R=tournament(old_mask,6,schema(6)[0])
        graphs=[attach(R,contact,9,3,x,4) for x in (405,407)]
        changed=[(i,a^b) for i,(a,b) in enumerate(zip(*graphs)) if a!=b]
        assert changed==[(7,1<<18),(18,1<<7)]
        assert [sum(paths(rows)[-1]) for rows in graphs]==expected
    # Positive controls at the least bit, a deeper bit, and a core contact.
    for m in (0,1,3,9):
        M=1<<m
        for y in range(1,60):
            x0=2*M
            v=M//2
            w=reverse(v,m)
            extra=(M-1-w+1-(v>>(m-1))) if m else 0
            add=A[5] if not m else 0
            u=M*(A[1]*y+A[3])+add-2
            if u%29:continue
            z=u//29+extra
            if z%2:continue
            x=2*M*z+v
            assert value(x+M,y,A)-value(x,y,A)==2
            assert (x,y,m) in set(inverse_ray(A,value(x,y,A),2))
            break
        else:raise AssertionError(m)
    Z=tracked(43)
    witnessed=False
    for bit in range(6):
        for x,y in product(range(12),repeat=2):
            a,b=value(x,y,Z[0]),value(x,y,Z[1<<bit])
            if abs(a-b)==2:
                assert ((x,y),(b-a)//2) in set(core_inversions(Z[0],Z[1<<bit],(a+b)//2))
                witnessed=True
                break
    assert witnessed
    assert enumerate_target(PERFECT)==([],[])


if __name__=='__main__':
    main()
