from collections import Counter
from itertools import product
from math import comb

def tab(n=14):
    f=[[0]*(n+6) for _ in range(n+1)]
    f[0][0]=1
    for m in range(1,n+1):
        for k in range(1,m+1):
            f[m][k]=k*(f[m-1][k-1]+f[m-1][k])
    return f
f=tab()
def conv(a,b):
    c=Counter()
    for idx,w in a.items():
        for j,v in b.items():
            c[tuple(x+y for x,y in zip(idx,j))]+=w*v
    return c

def segment(S,E,empty):
    N=Counter()
    if empty: N[(0,0,0)]=1; N[(1,1,1)]=-1
    for i in range(3):
        if S>>i&1:
            a=[0]*3
            for r in range(3):
                j=(i+r)%3; a[j]+=1
                if E>>j&1: N[tuple(a)]+=1
    return N

base={(1,1,1):3,(2,1,1):1,(1,2,1):1,(1,1,2):1,(2,2,1):1,(2,1,2):1,(1,2,2):1}
one=conv(conv({(0,0,0):1,(0,0,1):1},{(0,0,0):1,(0,1,0):1,(1,1,0):1}),
         {(0,0,0):1,(1,0,0):1,(1,1,0):1})
def two(d,e):
    de=conv(conv(segment(7,7^d,True),segment(d,7^e,True)),segment(e,7,True))
    ed=conv(conv(segment(7,7^e,True),segment(e,7^d,False)),segment(d,7,True))
    de.update(ed)
    return de
def H(N,g,a,b,c):
    return sum(coeff*comb(k+g-1,g-1)*f[a][k+i]*f[b][k+j]*f[c][k+l]
               for k in range(min(a,b,c)+1) for (i,j,l),coeff in N.items())
goal={7,21,63,189}
assert [(a,b,c,H(base,1,a,b,c)) for a,b,c in product(range(1,9),repeat=3)
        if a<=b<=c and H(base,1,a,b,c)%504 in goal]==[(2,4,4,6069)]
assert [(a,b,c,H(one,2,a,b,c)) for a,b,c in product(range(1,9),repeat=3)
        if a<=b and H(one,2,a,b,c)%504 in goal]==[(2,4,3,6069),(4,4,1,6069)]
total=large=0
for d,e in product(range(8),repeat=2):
    N=two(d,e)
    for a,b,c in product(range(1,9),repeat=3):
        z=H(N,3,a,b,c)%504
        assert not(a==b==c and z in goal)
        total+=z in goal
        large+=min(a,b,c)>=3 and z in (63,189)
assert (total,large)==(240,48)
for d,e in product(range(8),repeat=2):
    N=two(d,e)
    for a,b,c in product(range(1,12),repeat=3):
        h=H(N,3,a,b,c)
        assert h>0
        while h%3==0: h//=3
        assert h!=7

def direct(a,b,c,d=None,e=None):
    q=[0]*a+[1]*b+[2]*c+([3] if d is not None else [])+([4] if e is not None else [])
    n=len(q); rows=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            s,t=q[i],q[j]
            if t<3: fw=s==t or (s+1)%3==t
            elif s==3: fw=True
            else: fw=not((d if t==3 else e)>>s&1)
            if fw: rows[i]|=1<<j
            else: rows[j]|=1<<i
    D=[[0]*n for _ in range(1<<n)]
    for i in range(n): D[1<<i][i]=1
    for m in range(1,len(D)):
        for i,v in enumerate(D[m]):
            if v:
                r=rows[i]&~m
                while r:
                    p=r&-r;r^=p
                    D[m|p][p.bit_length()-1]+=v
    return sum(D[-1])
for a,b,c in product(range(1,5),repeat=3):
    assert direct(a,b,c)==H(base,1,a,b,c)
    assert direct(a,b,c,d=1)==H(one,2,a,b,c)
for d,e in product(range(8),repeat=2):
    for a,b,c in [(1,1,1),(2,1,2)]:
        assert direct(a,b,c,d,e)==H(two(d,e),3,a,b,c)

def step(x): return (3*x-1)//2 if x&1 else x//2
def word(x,k):
    a=0
    for j in range(k):
        a|=(x&1)<<j
        x=step(x)
    return a
for k in range(2,15):
    M=1<<(k+1); U=1
    for j in range(1,k):
        U=(U+(1<<(j+1))*U*U)%M
    phase=pow(3,k+1,M)
    W=set()
    for j in range(1<<(k-1)):
        W.add(word((1+phase*U)%M//2,k))
        phase=3*phase%M
    assert len(W)==1<<(k-1) and all(not (w&2) for w in W)
for j in range(1,11):
    x=(1<<(1<<j))+1
    for bit in [1]*(1<<j)+[0]+[1]*(j+1)+[0]:
        assert x&1==bit
        x=step(x)
    u=(3**(1<<j)-1)//(1<<(j+2))
    assert x==(1+3**(j+1)*u)//2
    assert x%63==[5,5,50,50,41,41][(j-1)%6]
