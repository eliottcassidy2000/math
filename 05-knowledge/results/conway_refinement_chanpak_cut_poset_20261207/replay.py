from math import isqrt,gcd
from itertools import combinations
from pathlib import Path

def count(a):
    n=len(a);F=(1<<n)-1;d=[[0]*n for _ in range(1<<n)]
    for i in range(n):d[1<<i][i]=1
    for s in range(1,F):
        for i,v in enumerate(d[s]):
            if not v:continue
            W=a[i]&~s
            while W:
                z=W&-W;W-=z;d[s|z][z.bit_length()-1]+=v
    return sum(d[F])

def add(a,m):
    n=len(a)
    return [r|((not(m>>i&1))<<n) for i,r in enumerate(a)]+[m]

def flip(a,i,j):
    b=a.copy();b[i]^=1<<j;b[j]^=1<<i
    return b

W={}
for line in Path(__file__).with_name('small-witnesses.txt').read_text().splitlines():
    h,_,r=line.partition(':')
    W[int(h)]=list(map(int,r.split()))
assert set(W)==set(range(1,106,2))-{7,21}
assert all(count(r)==h for h,r in W.items())

def options(a,b,c,d):
    G=gcd(a,c); A=a//G; C=c//G; t=b//C
    assert b==C*t and d==A*t
    return [(G//s,A*s,C*s,t//s) for s in range(1,gcd(G,t)+1) if gcd(G,t)%s==0]

bad=[]
for n in range(3,316,2):
    # Comparisons with the trivial (1,n) factorization always refine.
    pairs=[(a,n//a) for a in range(3,isqrt(n)+1,2)
           if n%a==0 and a in W and n//a in W]
    for A,B in combinations(pairs,2):
        o=options(*A,*B)
        if not any(all(t in W for t in row) for row in o):
            bad.append((n,A,B,o))
assert bad==[(315,(3,105),(5,63),[(1,3,5,21)]),
             (315,(5,63),(9,35),[(1,5,9,7)])]

a=[202,116,9,18,37,77,156,62]
assert count(a)==467 and count(add(a,127))==933
for i,j,h in [(2,4,469),(2,5,461),(1,5,467)]:
    a=flip(a,i,j)
    assert count(a)==h
assert count(add(a,16))==935
for p in [7,13,23]:
    for k in [3,7,11]:
        a,b=(p-1)//2,(k*p-1)//2
        assert a*(b+1)-b*(a+1)==(1-k)*p//2
        assert (a+b,a+b+2)==((k+1)*p//2-1,(k+1)*p//2+1)
print("Verified 51 small witnesses, the first two refinement failures at 315, the CRT margin grid, and the signed 467 detour.")
