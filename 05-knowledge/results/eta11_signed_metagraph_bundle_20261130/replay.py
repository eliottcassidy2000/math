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
from math import isqrt
from functools import cache
A=(26,28,41,112,100,67,7)
W=((5,6,0,1,3,4,2),(5,0,4,6,1,2,3),(6,2,0,3,5,1,4),
   (6,0,1,2,3,4,5),(6,1,4,2,5,0,3),(2,5,6,0,1,3,4))
def ck(x):
    if not x:raise AssertionError('exact replay failed')
def sign(w):
    return (-1)**sum(u>v for i,u in enumerate(w) for v in w[i+1:])
def iso(A,B,p):
    return all((A[i]>>j&1)==(B[p[i]]>>p[j]&1) for i in range(len(A)) for j in range(len(A)))
def join(parts):
    n=sum(len(B) for B,w in parts);A=[];P=()
    for B,w in parts:
        o=len(A);k=o+len(B)
        A.extend((a<<o)|(((1<<n)-1)^((1<<k)-1)) for a in B)
        P+=tuple(o+i for i in w)
    return tuple(A),P
def seed():
    C=mate(A,W[0])
    F=[next(p for p in permutations(range(7)) if p[W[0][0]]==w[0] and p[W[0][-1]]==w[-1] and iso(C,mate(A,w),p)) for w in W]
    Auto=[p for p in permutations(range(7)) if iso(A,A,p)]
    ck(set(W)<=set(paths(A)) and isstrong(A))
    ck(len({min(tuple(p[x] for x in w) for p in Auto) for w in W})==6)
    ck(Counter(sign(w) for w in W)=={-1:3,1:3})
    return F
def factor(x):
    a=2
    while a*a<=x:
        if not x%a:
            r=0
            while not x%a:x//=a;r+=1
            yield a,r
        a+=1
    if x>1:yield x,1
@cache
def ap(p):
    if p==11:return 1
    return p-sum((y*y+y-x*x*x+x*x+10*x+20)%p==0 for x in range(p) for y in range(p))
def tokens(p,a):
    b=1
    while (6**b)//2<max(p,abs(a)):b+=1
    sides={-1:[],1:[]}
    for w in product(range(6),repeat=b):
        s=(-1)**sum(sign(W[j])==-1 for j in w)
        if len(sides[s])<max(p,abs(a)):sides[s].append(w)
        if all(len(x)==max(p,abs(a)) for x in sides.values()):break
    s=-1 if a<0 else 1
    mon=sides[s][:abs(a)]
    if s==1:
        dim=sides[-1][:p];tail=sides[1][0]
    else:
        dim=sides[1][:p];tail=sides[-1][0]
    return b,mon,dim,tail
def words(p,r):
    a=ap(p)
    if p==11:
        yield (0,)*r;return
    b,m,d,t=tokens(p,a)
    def go(k):
        if k==0:yield ();return
        for x in m:
            for y in go(k-1):yield x+y
        if k>=2:
            for x in d:
                for y in go(k-2):yield x+t+y
    yield from go(r)
def eta(N):
    s=[0]*(N+1);s[1]=1
    for i in range(1,N+1):
        for _ in range(2+2*(i%11==0)):
            for k in range(N,i-1,-1):s[k]-=s[k-i]
    return s
def recurrence(n,absval=False):
    z=1
    for p,r in factor(n):
        a=ap(p);u,v=1,abs(a) if absval else a
        for k in range(2,r+1):
            u,v=v,(abs(a) if absval else a)*v+(p if absval else -p)*(p!=11)*u
        z*=v
    return z
def verify(n,seed_maps):
    pools=[list(words(p,r)) for p,r in factor(n)]
    c=Counter()
    for z in product(*pools):
        w=sum(z,()) or (0,)
        T,P=join([((0,),(0,))]+[(A,W[i]) for i in w])
        T0,P0=join([((0,),(0,))]+[(A,W[0]) for _ in w])
        if w:
            f=[0]
            for i in w:
                off=len(f);f.extend(off+j for j in seed_maps[i])
            ck(iso(mate(T0,P0),mate(T,P),f))
        c[sign(P)]+=1
    ck(sum(c.values())==recurrence(n,True) and c[1]-c[-1]==recurrence(n))
    print('index',n,'positive and negative marked representatives',c[1],c[-1])
def simultaneous(N,F):
    tags=0
    while 3**tags<N:tags+=1
    good=[i for i,w in enumerate(W) if sign(w)==1]
    coded={}
    for n in range(1,N+1):
        w=n-1;z=[]
        for j in range(tags):z.append(good[w%3]);w//=3
        coded[n]=[tuple(z)+sum(x,()) for x in product(*(words(p,r) for p,r in factor(n)))]
    M=max(len(w) for r in coded.values() for w in r); all_w=set()
    T0,P0=join([((0,),(0,))]+[(A,W[0])]*M);B0=mate(T0,P0)
    for n,ss in coded.items():
        v=0
        for w in ss:
            w=w+(0,)*(M-len(w));ck(w not in all_w);all_w.add(w)
            T,P=join([((0,),(0,))]+[(A,W[i]) for i in w]);f=[0]
            for i in w:
                off=len(f);f.extend(off+j for j in F[i])
            ck(iso(B0,mate(T,P),f))
            v+=sign(P)
        ck(v==recurrence(n))
    print('one bundle tags',N,'coefficient packets on',len(T0),'vertices using',len(all_w),'marked pairs')
def main():
    F=seed();e=eta(200)
    for n in range(1,201):ck(recurrence(n)==e[n])
    print('eta coefficients through 11:',e[1:12])
    for n in (1,2,3,4,5,6,7,8,9,10,11,16,25,32):verify(n,F)
    simultaneous(11,F)
if __name__=='__main__':main()
