# Two extreme words raise the cap-43 phase-menu lower bound to 1296

For the six-contrast (1152,1158) Gilbreath palette, the seven-common-name cap-43 phase-menu product is now in **[1296,3888]**. This improves the [864 lower bound](https://github.com/eliottcassidy2000/math/blob/e8fbec8a973182f513b83c79db3150584e708c39/research/gilbreath-cap43-phase-menu-joint-lower-864.md); the existing [3888 witness](https://github.com/eliottcassidy2000/math/blob/d40931ff94306e53ebf4329cbb056c26a4613dc9/research/gilbreath-cap43-phase-menu-upper-3888.md) remains the upper bound used here.

In the two [eligible named banks](https://github.com/eliottcassidy2000/math/blob/1664b796d1600ba09f18fc95c9549b5c5b7bd48a/research/gilbreath-seven-common-prime-names-free-phase-caps.md), a direct residue check shows that **both** extreme words (0 and 127) require a separate guard at each hole: every legal prime phase covers at most one hole. The all-B word can use one guard with unrestricted names, but *neither* bank contains such a prime. Thus each extreme determines a perfect matching, and jointly they pin *two* mandatory residues per prime, possibly equal.

Use W and E as in the previous certificate: W[w][i][r] is a coverage mask or −1 if blocked; E[i][w] is the bit mask of phases extendible when the other six menus are unrestricted. The following continuation gives the exact search. The 896-bit union prefilter is necessary but not sufficient: it checks each (word,hole) individually before the exact per-word OR replay.

```python
from functools import cache
from math import prod
N=7
def matches(w,i=0,h=0,R=()):
    if i==N:
        if h==127: yield R
        return
    for r,m in enumerate(W[w][i]):
        if m>0 and not h&m:
            yield from matches(w,i+1,h|m,(*R,r))
assert all(m<=0 or m.bit_count()==1 for w in (0,127) for row in W[w] for m in row)
A,B=list(matches(0)),list(matches(127))
assert (len(A),len(B))==(336,240)
V=[]; U=[]
for F0 in E:
    F=sorted(set(F0),key=lambda x:(x.bit_count(),x))
    V.append(tuple(z for j,z in enumerate(F) if not any(z&y==y for y in F[:j])))
    u=0
    for z in F: u|=z
    U.append(u)
def bits(z):
    while z:
        b=z&-z
        yield b
        z^=b
@cache
def extra(i,m):
    z=next((z for z in V[i] if not z&m),None)
    return 0 if z is None else 1+min(extra(i,m|b) for b in bits(z))
@cache
def menus(i,m,L):
    seen=set(); out=[]
    def visit(x):
        if x in seen or x.bit_count()+extra(i,x)>L: return
        seen.add(x)
        if x.bit_count()==L:
            rr=tuple(b.bit_length()-1 for b in bits(x))
            cov=0
            for w,row in enumerate(W):
                z=0
                for r in rr: z|=max(0,row[i][r])
                cov|=z<<(7*w)
            out.append((i,rr,cov))
            return
        z=next((z for z in V[i] if not z&x),U[i]&~x)
        for b in bits(z): visit(x|b)
    visit(m)
    return out
def works(R):
    for row in W:
        Z={0}
        for i,rr,c in R:
            Z={x|row[i][r] for x in Z for r in rr if row[i][r]>=0}
        if 127 not in Z: return False
    return True
allholes=(1<<896)-1
def check(Q):
    Q=sorted(Q,key=len)
    tail=[0]*8
    for j in range(6,-1,-1):
        tail[j]=tail[j+1]
        for row in Q[j]: tail[j]|=row[2]
    def dfs(j,c,R):
        if (c|tail[j])!=allholes: return
        if j==7:
            assert not works(R)
            return
        for m in Q[j]: dfs(j+1,c|m[2],(*R,m))
    dfs(0,0,())
seen=set()
for a in A:
    for b in B:
        S=tuple((1<<x)|(1<<y) for x,y in zip(a,b))
        if S in seen: continue
        seen.add(S)
        L=[s.bit_count()+extra(i,s) for i,s in enumerate(S)]
        if prod(L)>=1296: continue
        def choose(i,p,Q):
            if i==7:
                check(Q); return
            for h in range(L[i],1295//(p*prod(L[i+1:]))+1):
                M=menus(i,S[i],h)
                if M: choose(i+1,p*h,(*Q,M))
        choose(0,1,())
```

In the independent JS replay, 150 ordered matching pairs per bank passed the initial product bound. Each bank had 198 deduplicated matching-and-length cases. The 896-bit prefilter left 20,558 and 521,150 joint menu tuples, respectively; all failed the exact OR check. This concerns optional holes only.
