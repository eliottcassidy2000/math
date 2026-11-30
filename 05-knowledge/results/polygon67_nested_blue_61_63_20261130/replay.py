from itertools import permutations
from functools import cache
from math import gcd

def ck(x):
    if not x:raise AssertionError('exact replay failed')

def ord2(n):
    v=1; signed=None
    for k in range(1,n+1):
        v=2*v%n
        if v in (1,n-1) and signed is None:signed=(k,1 if v==1 else -1)
        if v==1:return k,signed
    raise ValueError

def qr(p):return {i*i%p for i in range(1,p)}

def dframe(p):
    D=qr(p);n=0
    for i in range(1,p):
        n+=(i in D)!=((2*i%p) in D)
    ck(n==p-1)
    ck(all(((i in D)==((-i%p) in D))==(p==61) for i in range(1,p)))

def tournament_h(A):
    n=len(A)
    @cache
    def F(S,v):
        if not S:return 1
        q=S&A[v];z=0
        while q:
            b=q&-q;q-=b;z+=F(S-b,b.bit_length()-1)
        return z
    return sum(F(((1<<n)-1)^(1<<v),v) for v in range(n))

def triangle(A):
    n=len(A)
    return sum(1 for i in range(n) for j in range(n) for k in range(n)
        if (A[i]>>j&1) and (A[j]>>k&1) and (A[k]>>i&1))//3

def d63():
    H=[[1]]
    for depth in range(6):
        S=list(map(list,zip(*H)))
        H=[r+r for r in H]+[[-x for x in r]+r for r in S]
    signs=H[0][:]
    A=[{j-1 for j in range(1,64) if j!=i and signs[i]*H[i][j]*signs[j]==1}
       for i in range(1,64)]
    for i in range(63):
        ck(len(A[i])==31)
        for j in range(i):
            ck((i in A[j])!=(j in A[i]))
            ck(len(A[i]&A[j])==15)
    print('noncirculant 63-site DRT from skew Hadamard doubling')
def main():
    for p in (61,63,67):
        o,(h,s)=ord2(p); phi=sum(gcd(a,p)==1 for a in range(p))
        print('modulus',p,'rotation degree',o,'chord degree',h,'sign',s,'chord factors',phi//(2*h))
    dframe(61);dframe(67); d63()
    D=qr(67)
    for k in range(1,9):
        P=[(0,)+w+(8,) for w in permutations(range(1,8),k-1)
           if all((v-u)%67 in D for u,v in zip((0,)+w,w+(8,)))]
        BB=[p for p in P if tuple(8-x for x in reversed(p))==p]
        print('cycle length',59+k,'paths',len(P),'reflected',len(BB))
    paths=[(0,4,8),(0,6,4,2,8),(0,6,7,4,1,2,8),tuple(range(9))]
    old=set()
    for k,P in zip((61,63,65,67),paths):
        cyc=P+tuple(range(9,67))
        ck(len(cyc)==k and old<set(cyc));old=set(cyc)
        ck(all((cyc[(i+1)%k]-v)%67 in D for i,v in enumerate(cyc)))
        at=cyc.index(38)
        cut=cyc[at:]+cyc[:at]
        ck(cut[-1]==37 and cut==tuple((8-v)%67 for v in reversed(cut)))
        print('nested blue cycle',k,'pocket',P)
    A=(102,252,248,241,225,192,128,1)
    B=list(A);B[0]^=1<<4;B[4]^=1
    ck((tournament_h(A),tournament_h(tuple(B)),triangle(A),triangle(B))==(63,61,8,7))
    print('ordinary 63 -> 61: cyclic triangles 8 -> 7')
if __name__=='__main__':main()
