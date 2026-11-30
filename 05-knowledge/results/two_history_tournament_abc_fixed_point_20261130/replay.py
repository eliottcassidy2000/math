from itertools import combinations, permutations
from functools import cache
from math import comb

def tournament(n, mask):
    A=[[0]*n for _ in range(n)]
    for k,(u,v) in enumerate(combinations(range(n),2)):
        A[u][v]=(mask>>k)&1
        A[v][u]=1-A[u][v]
    return A

def core(A,S): return [[A[i][j] for j in S] for i in S]

def char(A):
    n=len(A); P=[[int(i==j) for j in range(n)] for i in range(n)]
    tr=[0]; c=[1]; out=[[j for j in range(n) if A[i][j]] for i in range(n)]
    for k in range(1,n+1):
        P=[[sum(P[j][r] for j in out[i]) for r in range(n)] for i in range(n)]
        tr.append(sum(P[i][i] for i in range(n)))
        s=-sum(c[k-j]*tr[j] for j in range(1,k+1))
        if s%k: raise ArithmeticError('Newton division was not exact')
        c.append(s//k)
    return tuple(c)

def channels(A,u,v):
    S=[i for i in range(len(A)) if i not in (u,v)]
    p=char(core(A,S)); L=len(S)
    a=[A[u][i] for i in S]; b=[A[v][i] for i in S]
    B=[]
    for k in range(L):
        B.append(sum(a[k]*A[j][v]-b[k]*A[j][u] for k,j in enumerate(S)))
        a,b=([sum(z[k]*A[i][j] for k,i in enumerate(S)) for j in S] for z in (a,b))
    return (0,0,0)+tuple(sum(p[j]*B[k-j] for j in range(k+1)) for k in range(L))

def flip(A,u,v):
    B=[r[:] for r in A]; B[u][v],B[v][u]=A[v][u],A[u][v]; return B

def H(A):
    n=len(A)
    @cache
    def f(S,v):
        if not S:return 1
        return sum(f(S^(1<<u),u) for u in range(n) if (S>>u)&1 and A[u][v])
    return sum(f(((1<<n)-1)^(1<<v),v) for v in range(n)) if n else 1

def check(x):
    if not x: raise AssertionError("replay check failed")

def make(signs):
    N=len(signs); A=[[0]*(N+2) for _ in range(N+2)]
    for i,j in combinations(range(N),2): A[i][j]=1
    for i,s in enumerate(signs):
        A[N][i]=A[i][N+1]=int(s==1)
        A[N+1][i]=A[i][N]=int(s==-1)
    A[N][N+1]=1
    return A

def profile(A):
    n=len(A)
    S=[[i for i in range(n) if mask>>i&1] for mask in range(1<<n)]
    det=[char(core(A,s))[-1] for s in S]
    paths=[H(core(A,s)) for s in S]
    for m,s in enumerate(S):
        k=m; result=rhs=0
        while True:
            result+=det[k]*paths[m^k]
            rhs+=(-1)**len(S[k])*det[k]
            if not k:break
            k=(k-1)&m
        check(result==rhs)

def signature(signs):
    N=len(signs)
    c=[(i+j)//2 for i,j in zip(signs,reversed(signs))]
    gap=-(sum(a<<i for i,a in enumerate(c))+c[0])
    d=(0,0,0)+tuple(sum(c[j]*comb(j,k) for j in range(k,N)) for k in range(N))
    return d,gap

def main():
    tested=0
    for n in range(2,6):
        for mask in range(1<<(n*(n-1)//2)):
            A=tournament(n,mask); a=char(A)
            for u,v in combinations(range(n),2):
                b=char(flip(A,u,v)); c=channels(A,u,v)
                check(c==tuple((x-y)*(2*A[u][v]-1) for x,y in zip(a,b)))
                tested+=1
    print("literal edge-flip determinant comparisons through order five:",tested)
    A=tournament(6,15025); B=flip(A,2,5)
    for M in (A,B):profile(M)
    check(char(A)==char(B)==(1,0,0,-7,-9,-7,-2))
    check((H(A),H(B))==(33,37))
    print("uniform-spectrum collision:",char(A),"H:",H(A),H(B),"; both squarefree quotient identities passed")
    tested=0; twos={}
    for N in range(1,8):
        for mask in range(1<<N):
            signs=[2*((mask>>i)&1)-1 for i in range(N)]
            A=make(signs); B=flip(A,N,N+1)
            dx,gap=signature(signs)
            check(channels(A,N,N+1)==dx)
            check(H(A)-H(B)==gap)
            if abs(gap)==2:twos[N]=twos.get(N,0)+1
            tested+=1
    check(twos=={1:2,3:4})
    print("complementary sign words:",tested,"; +2 counts by core order:",twos)
    for k in (2,4,6):
        N=1<<k
        signs=[(-1)**i.bit_count() for i in range(N)]
        dx,gap=signature(signs)
        m=next(i for i,x in enumerate(dx) if x)
        expected=1
        for j in range(k):expected*=1-(1<<(1<<j))
        A=make(signs)
        check(channels(A,N,N+1)==dx)
        check(m==k+3 and gap==-(1+expected) and abs(gap)%8==4)
        if k==2:check(H(A)-H(flip(A,N,N+1))==gap)
        print("Thue-Morse k =",k,", n =",N+2,", first trace difference at",m,", signed H gap =",gap)
if __name__=="__main__":main()
