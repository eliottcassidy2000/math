"""Small independent replay of the moving short-score pump."""
from functools import lru_cache
from math import comb

def board(c,n=7):
    A=[0]*n
    for j in range(n):
        for i in range(j):
            u,v=(i,j) if c>>(j*(j-1)//2+i)&1 else (j,i)
            A[u]|=1<<v
    return A

def objects(A):
    N=(1<<len(A))-1
    @lru_cache(None)
    def start(S,i):
        B=S^(1<<i)
        return sum(start(B,j) for j in range(len(A)) if (A[i]&B)>>j&1) if B else 1
    @lru_cache(None)
    def H(S):
        return sum(start(S,i) for i in range(len(A)) if S>>i&1) if S else 1
    return start,H,N

def registers(A,v):
    start,H,N=objects(A)
    W=N^(1<<v)
    K=H(W)
    Q=sum(start(S,v)*H(N^S) for S in range(1,N+1) if S>>v&1)
    rev=[N^(1<<i)^r for i,r in enumerate(A)]
    E=objects(rev)[0](N,v)
    a=[0,0,0]
    for S in range(W+1):
        if S&~W or W.bit_count()-S.bit_count()>2:continue
        a[W.bit_count()-S.bit_count()]+=sum(start(S,i) for i in range(len(A)) if (S&A[v])>>i&1)
    return (H(N),K,Q,E,*a)

def add(A,v):
    n=len(A)
    return [bits | ((i!=v)<<n) for i,bits in enumerate(A)]+[1<<v]

even=[(1049680,0,(57,3,63,3,3,9,15)),(82449,1,(59,3,63,3,3,10,15)),(279064,2,(45,23,83,7,3,11,12))]
odd=[(537390,0,(113,33,141,23,11,19,18)),(156330,1,(111,37,145,23,11,19,19))]
for bank,parity,k in [(even,0,3),(odd,1,4)]:
    result=[]; scores=set()
    for c,v,spec in bank:
        T=board(c)
        assert registers(T,v)==spec
        h,K,Q,E,a0,a1,a2=spec
        for j in range(k):T=add(T,v)
        _,H,N=objects(T)
        assert len(T)%2==parity
        assert H(N)==(Q-K)*2**k+h-Q+2*K-E
        long=a1+k*a0 if parity==0 else a0+a2+k*a1+comb(k,2)*a0
        scores.add(H(N)-2*long);result.append(H(N))
    assert len(scores)==1
    assert result==list(range(result[0],result[-1]+1,2))
    print(7+k,result,'short score',next(iter(scores)))

# Genuine gapless adjacent-order handoff: the two lattices abut, not overlap.
left=[(43089667362,1,(1359,251,1635,187,92,189,191)),
      (35503211648,0,(1407,171,1555,153,92,190,198))]
right=[(2349930497,1,(735,85,777,85,29,80,101)),
       (2349205541,1,(737,97,789,97,29,80,102))]
for bank,k,expected,short in [(left,3,[11111,11113],10181),(right,4,[11115,11117],9867)]:
    seen=[];scores=set()
    for c,v,spec in bank:
        T=board(c,9)
        assert registers(T,v)==spec
        h,K,Q,E,a0,a1,a2=spec
        for _ in range(k):T=add(T,v)
        _,H,N=objects(T)
        assert H(N)==(Q-K)*2**k+h-Q+2*K-E
        long=a1+k*a0 if len(T)%2==0 else a0+a2+k*a1+comb(k,2)*a0
        seen.append(H(N));scores.add(H(N)-2*long)
    print(9+k,seen,'short score',scores)
    assert seen==expected and scores=={short}
