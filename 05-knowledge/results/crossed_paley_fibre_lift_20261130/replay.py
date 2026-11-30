from itertools import combinations
from functools import cache

def hp(A):
    n=len(A)
    @cache
    def dp(S,v):
        if not S:return 1
        q=A[v]&S; r=0
        while q:
            b=q&-q;q-=b
            r+=dp(S^b,b.bit_length()-1)
        return r
    return sum(dp(((1<<n)-1)^(1<<v),v) for v in range(n))

def tournament(n,mask,E):
    A=[0]*n
    for i in range(n-1):A[i]|=1<<(i+1)
    for k,(i,j) in enumerate(E):
        if mask>>k&1:A[j]|=1<<i
        else:A[i]|=1<<j
    return tuple(A)

def paths(A):
    n=len(A)
    def go(S,p):
        if not S:yield p; return
        q=A[p[-1]]&S
        while q:
            b=q&-q;q-=b
            yield from go(S^b,p+(b.bit_length()-1,))
    for i in range(n):yield from go(((1<<n)-1)^(1<<i),(i,))

def maskof(A,p,E):
    return sum(((A[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(E))

def guard(A,v):
    n=len(A); I=((1<<n)-1)^A[v]^(1<<v)
    c=0; b=0
    for i in range(n):
        if A[v]>>i&1:
            j=A[i]&I
            if j:
                c+=1
                b|=j
    return min(c,b.bit_count())<=1

def double(A,v):
    n=len(A); B=list(A)+[A[v]]
    B[v]|=1<<n
    for i in range(n):
        if A[i]>>v&1:B[i]|=1<<n
    return tuple(B)

def coeff(A,v):
    return (hp(double(A,v))-hp(A))//2

def require(x):
    if not x:raise AssertionError('failed')
def flip(A,u,v):
    B=list(A); B[u]^=1<<v; B[v]^=1<<u; return tuple(B)
def tr(n):return tuple(((1<<n)-1)^((1<<(i+1))-1) for i in range(n))
def cayley(p,L):return tuple(sum(1<<j for j in range(p) if (j-i)%p in L) for i in range(p))
def sub(A,v,B):
    n=len(A); m=len(B); idx=[i for i in range(n) if i!=v]; sizes=[1]*n;sizes[v]=m
    s=[]; t=0
    for k in sizes:s.append(t);t+=k
    out=[0]*t
    for i in range(n):
        c=0
        for j in range(n):
            if A[i]>>j&1:c|=((1<<sizes[j])-1)<<s[j]
        for k in range(sizes[i]):out[s[i]+k]=c|((B[k]<<s[i]) if i==v else 0)
    return tuple(out)
def induced(A,S):
    a=[i for i in range(len(A)) if S>>i&1]
    return tuple(sum(((A[i]>>j)&1)<<k for k,j in enumerate(a)) for i in a)
def P2(A):
    if not A:return 1
    m=(1<<len(A))-1
    h=[hp(induced(A,r)) if r else 1 for r in range(m+1)]
    return sum(h[r]*h[m^r] for r in range(m+1))
def prime(n):
    return n>1 and all(n%d for d in range(2,int(n**0.5)+1))
def main():
    P=cayley(7,{1,2,4}); C=cayley(7,{1,2,3}); cycle=(2,4,1)
    F=(210,124,249,241,224,193,128,2)
    G=F
    for u,v in ((0,2),(0,5),(2,4)):
        G=flip(G,u,v)
    require(G==(246,124,232,241,228,192,128,2))
    for A,h,b in ((P,189,1638),(C,175,1638)):
        require(hp(A)==h and P2(A)==b+2*h)
    for A,h,c in ((F,105,87),(G,101,87)):
        require(guard(A,7) and hp(A)==h and hp(double(A,7))==h+2*c)
        print('rooted host',A,'root 7 profile',h,c)
    done=0
    for n in range(1,6):
        E=[(u,v) for u,v in combinations(range(n),2) if v>u+1]
        for t in range((1<<len(E)) if n<=4 else 1):
            O=tournament(n,t,E);h=hp(O);p=P2(O)
            W=sub(cycle,1,O); W=sub(W,0,P)
            require(hp(W)==21*(87*p-69*h))
            require(hp(sub(F,7,O))==87*p-69*h)
            require(hp(sub(G,7,O))==87*p-73*h)
            done+=1
    print('literal simultaneous division and three-edit change verified on',done,'exteriors')
    for j in range(1,6):
        h=87*8**j-73
        require(h%7==0 and (h+4)%7==4)
        print('seven lane',j,'height',h,'quotient',h//7,'prime',prime(h//7))
if __name__=='__main__':main()
