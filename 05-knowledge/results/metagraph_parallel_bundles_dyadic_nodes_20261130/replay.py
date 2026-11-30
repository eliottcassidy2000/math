from itertools import combinations,permutations,product
from collections import Counter,defaultdict

def paths(A):
    n=len(A)
    def dfs(S,w):
        if not S:yield w;return
        q=S&A[w[-1]]
        while q:
            b=q&-q;q-=b
            yield from dfs(S-b,w+(b.bit_length()-1,))
    for i in range(n):yield from dfs(((1<<n)-1)^(1<<i),(i,))
def canon(A,ports=()):
    n=len(A);D={}
    for i,x in enumerate(A):D.setdefault((ports.index(i) if i in ports else len(ports),x.bit_count()),[]).append(i)
    best=None
    for r in product(*(permutations(D[k]) for k in sorted(D))):
        p=sum(r,())
        a=tuple(sum(((A[p[i]]>>p[j])&1)<<j for j in range(n)) for i in range(n))
        if best is None or a<best:best=a
    return best
def mate(A,w):
    n=len(A);B=list(A)
    for a,b in zip(w,w[1:]):B[a]^=1<<b;B[b]^=1<<a
    return tuple(B)  # path-only reversal, same merged node; switching all arrows gives literal mate
def isstrong(A):
    s=1
    for _ in A:
        for i,d in enumerate(A):
            if s>>i&1:s|=d
    t=1
    for _ in A:
        for i,d in enumerate(A):
            if d&t:t|=1<<i
    return s==t==(1<<len(A))-1
def census(n):
    E=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
    seen={}
    def mask(A,w):
        return sum(((A[w[j]]>>w[i])&1)<<k for k,(i,j) in enumerate(E))
    def refl(m):
        return sum(((m>>k)&1)<<E.index((n-1-j,n-1-i)) for k,(i,j) in enumerate(E))
    J=(1<<len(E))-1;cens={}
    for t in range(J+1):
        if t in seen:continue
        A=[0]*n
        for i in range(n-1):A[i]|=1<<(i+1)
        for k,(i,j) in enumerate(E):
            if t>>k&1:A[j]|=1<<i
            else:A[i]|=1<<j
        A=tuple(A)
        pp={}
        for w in paths(A):pp[mask(A,w)]=w
        for m in pp:seen[m]=t
        cens[t]=A,pp
    return E,J,seen,cens,refl
def conv(A):
    m=(1<<len(A))-1
    return tuple(m^a^(1<<i) for i,a in enumerate(A))
def join(A,B):
    u=len(A);return tuple(a|(((1<<len(B))-1)<<u) for a in A)+tuple(b<<u for b in B)
def ck(x):
    if not x:raise AssertionError("exact replay failed")
from math import factorial,gcd
from fractions import Fraction
def partitions(n,lo=1):
    if not n:yield ();return
    for d in range(lo,n+1):
        for tail in partitions(n-d,d):yield (d,)+tail
def parity(n):
    m,e=divmod(n,2);t=Fraction();s=Fraction()
    for L in partitions(n):
        if any(a%2==0 for a in L):continue
        z=1
        for a,j in Counter(L).items():z*=a**j*factorial(j)
        E=sum((a-1)//2 for a in L)+sum(gcd(a,b) for a,b in combinations(L,2))
        t+=Fraction(1<<E,z)
    for L in partitions(m):
        if any(a%2==0 for a in L):continue
        z=1
        for a,j in Counter(L).items():z*=(2*a)**j*factorial(j)
        E=m+e*len(L)+2*sum(gcd(a,b) for a,b in combinations(L,2))
        s+=Fraction(1<<E,z)
    ck(t.denominator==s.denominator==1)
    return int(t),int(s)

A0=(26,28,41,112,100,67,7)
P=((5,6,1,3,4,2,0),(5,0,4,2,3,6,1),(5,1,2,3,4,6,0),(5,1,4,2,0,3,6),
   (6,2,3,4,5,0,1),(6,0,3,4,5,1,2),(6,0,3,4,2,5,1),(2,5,1,3,4,6,0))
def glue(parts):
    A=(); w=()
    for B,p in parts:
        w+=tuple(v+len(A) for v in p)
        A=join(A,B)
    return A,w
def relabel(A,B,f):
    return all(((A[i]>>j)&1)==((B[f[i]]>>f[j])&1) for i in range(len(A)) for j in range(len(A)))
def seed():
    pp=[mate(A0,p) for p in P]
    maps=[]
    for M,w in zip(pp,P):
        maps.append(next(f for f in permutations(range(7)) if f[P[0][0]]==w[0] and f[P[0][-1]]==w[-1] and relabel(pp[0],M,f)))
    au=[p for p in permutations(range(7)) if relabel(A0,A0,p)]
    ck(isstrong(A0) and set(P)<=set(paths(A0)))
    ck(len({min(tuple(f[i] for i in w) for f in au) for w in P})==8)
    print('seed H, Aut, frame choices',len(list(paths(A0))),len(au),len(P))
    return maps
def lifted(maps,k,blue):
    def bits(z):
        ans=[((A0,P[i]),maps[i]) for i in z]
        if blue:
            ans+=[(((0,),(0,)),(0,))]
            ans+=[((conv(A0),tuple(reversed(P[i]))),maps[i]) for i in reversed(z)]
        else:
            ans=[(((0,),(0,)),(0,))]+ans
        return ans
    base,w0=glue([x for x,b in bits([0]*k)])
    M0=mate(base,w0)
    for z in product(range(8),repeat=k):
        ans=bits(z);A,w=glue([x for x,b in ans]);M=mate(A,w)
        f=[]
        for _,p in ans:
            u=len(f);f.extend(u+i for i in p)
        ck(relabel(M0,M,f))
        if blue:
            ck(all((A[w[i]]>>w[j]&1)==(A[w[-1-j]]>>w[-1-i]&1) for i,j in combinations(range(len(A)),2)))
    ck(not isstrong(base) and isstrong(M0))
    print('lift blue',blue,'order',len(base),'literal merged line lower bound',8**k*(1 if blue else 2))

def main():
    import sys
    tsv=open(sys.argv[1],"w") if len(sys.argv)>1 else None
    if tsv:print('order\tclass_mask_a\tclass_mask_b\tblue_lines\tblack_lines',file=tsv)
    for n in range(3,8):
        E,J,seen,reps,refl=census(n)
        c={x:min(x,seen[refl(x)]) for x in reps}
        mul=defaultdict(lambda:[0,0])
        for t in range(J+1):
            u=t^J
            if t<u:
                a,b=sorted([c[seen[t]],c[seen[u]]])
                mul[a,b][int(t!=refl(t))]+=1
        ck(all(k%2==0 for b,k in mul.values()))
        m=len(set(c.values())); sc=sum(seen[refl(x)]==x for x in reps)
        ck(parity(n)==(len(reps),sc))
        print(n,len(reps),sc,m,'pairs',len(mul),'black>=4',sum(k>=4 for b,k in mul.values()),
              'blue>=2',sum(b>=2 for b,k in mul.values()),'max',max(b+k for b,k in mul.values()))
        if tsv:
            for (a,b),(x,y) in sorted(mul.items()):
                if x+y>=2:print(n,a,b,x,y,sep='\t',file=tsv)
    if tsv:tsv.close()
    for n in range(3,23):
        m,e=divmod(n,2);t,s=parity(n)
        ck(t%(1<<((n-1)//2))==s%(1<<(m-1+e))==0)
    g=seed()
    for k in (1,2):
        for b in (False,True):lifted(g,k,b)
if __name__=='__main__':main()
