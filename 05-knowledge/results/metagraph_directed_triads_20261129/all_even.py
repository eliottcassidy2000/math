"""Explicit anchored blue closed/open returns: no search or canonicalizer for n>=8."""
from itertools import combinations
from sys import argv

def mirror(w,n):
    return tuple(n-1-v for v in reversed(w))

def complement(a,p):
    n=len(a)
    b=[(1<<n)-1 ^ (1<<i) ^ a[i] for i in range(n)]
    for u,v in zip(p,p[1:]):
        assert a[u]>>v&1
        b[u]^=1<<v
        b[v]^=1<<u
    return b

def relabel(a,order):
    return [sum((a[u]>>v&1)<<j for j,v in enumerate(order)) for u in order]

def increasing(n,back=()):
    a=[sum(1<<j for j in range(i+1,n)) for i in range(n)]
    for i,j in back:
        assert i<j
        a[i]^=1<<j
        a[j]^=1<<i
    return a

def reversed_pairs(*words):
    return {(u,v) for w in words for u,v in zip(w,w[1:])}

def data(n):
    assert n>=8 and n%2==0
    m=n//2
    R=tuple(range(n-1,-1,-1))
    s=2+m%2
    blocks=[tuple(range(1,s+1))]+[(i,i+1) for i in range(s+1,m-1,2)]
    b,c=list(zip(*[(u[0],u[-1]) for u in blocks]))
    left=(m,)+tuple(i for w in reversed(blocks) for i in w)+(0,)
    q=left+mirror(left,n)
    F=list(range(n))
    F[:s]=list(range(1,s))+[0]
    F[-s:]=mirror(F[:s],n)
    F[m-1],F[m]=m,m-1
    starts=(0,)+b[1:]
    ends=list(c)
    L,U=(0,),tuple(range(1,s+1))
    for x,y in zip(starts[1:],ends[1:]):
        L,U=U+(x,),L+(y,)
    X=L+(m-1,)+mirror(U,n)
    Y=mirror(X,n)
    if X[0]!=0:X,Y=Y,X
    assert X[0]==0 and Y[-1]==n-1
    p=mirror(X,n)+mirror(Y,n)
    E=increasing(n,[(0,n-1)])
    Q=complement(E,range(n))
    B=complement(Q,q)
    raw={(0,1),(m-2,m-1),(0,c[0]),(b[-1],m)}
    raw.update(zip(c[:-1],b[1:]))
    raw.update(zip(b[:-1],c[1:]))
    raw={*raw,*((n-1-v,n-1-u) for u,v in raw),(m-1,m)}
    assert B==increasing(n,raw)
    B2=relabel(B,F)
    assert B2==increasing(n,reversed_pairs(X,Y))
    assert B2==relabel(complement(E,p),R)
    assert all(tuple(sorted(w))==tuple(range(n)) and w==mirror(w,n) for w in (p,q))
    assert E[p[0]]>>p[-1]&1 and Q[q[-1]]>>q[0]&1
    for K in (E,B,Q):
        assert all((K[u]>>v&1)==(K[n-1-v]>>(n-1-u)&1) for u,v in combinations(range(n),2))
    def minimum(a):
        d=[k.bit_count() for k in a]
        return sorted(d).count(1), [d[(x & -x).bit_length()-1] for x in a if x.bit_count()==1]
    assert minimum(E)[0]==2 and minimum(Q)==(1,[2])
    assert minimum(B2)==(1,[X[1]]) and X[1]>=3
    d=lambda a: sorted(v.bit_count() for v in a)
    assert d(E)==sorted([*range(1,n-1),1,n-2])
    assert d(B)==d(Q)==sorted([*range(1,n-1),2,n-3])
    return (E,B,Q), (p,q,F)

if __name__=='__main__':
    stop=int(argv[1]) if len(argv)>1 else 160
    for n in range(8,stop+1,2):
        _,frames=data(n)
        if n==10: print('n=10 p, q, F:',frames)
    print('Verified all arcs, two reflected frames, and nonisomorphism through order',stop)
