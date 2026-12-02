from itertools import permutations, product
from math import cos, pi, sqrt

A=[238,236,248,240,195,16,160,32]
B=[128,21,17,151,129,95,159,38]
converse_label=[0,4,2,1,7,5,3,6]

def endpoint_dp(rows):
    n=len(rows)
    full=(1<<n)-1
    dp=[[0]*n for _ in range(full+1)]
    for i in range(n): dp[1<<i][i]=1
    for s in range(1,full):
        for i,w in enumerate(dp[s]):
            if not w: continue
            q=rows[i] & (full^s)
            while q:
                bit=q&-q
                q^=bit
                dp[s|bit][bit.bit_length()-1]+=w
    return dp

def H(rows):
    return sum(endpoint_dp(rows)[-1])

def extend(rows,m):
    n=len(rows)
    return [r|((((m>>i)&1)^1)<<n) for i,r in enumerate(rows)]+[m]

def children(rows,target):
    n=len(rows); F=(1<<n)-1
    rev=[sum(1<<j for j in range(n) if rows[j]>>i&1) for i in range(n)]
    E=endpoint_dp(rows); S=endpoint_dp(rev)
    C=[[0]*n for _ in range(n)]
    for m in range(1,F):
        for i,a in enumerate(E[m]):
            if a:
                for j,b in enumerate(S[F^m]):
                    C[i][j]+=a*b
    for o in range(1,F):
        O=[i for i in range(n) if o>>i&1]
        I=[i for i in range(n) if not (o>>i&1)]
        h=sum(S[F][j] for j in O)+sum(E[F][i] for i in I)+sum(C[i][j] for i in I for j in O)
        if h==target:
            yield o,extend(rows,o)

def canonical(rows):
    # Score groups must stay consecutive in a score-ordered labeling.
    n=len(rows)
    G={}
    for i,r in enumerate(rows): G.setdefault(r.bit_count(),[]).append(i)
    def code(p):
        m=0
        for a,i in enumerate(p):
            for j in p[a+1:]: m=2*m+((rows[i]>>j)&1)
        return m
    return min(code(sum(parts,())) for parts in product(*(permutations(G[d]) for d in sorted(G))))

def run_census():
    rep=[[0]]
    for n,want in enumerate([1,2,4,12,56,456,6880],2):
        nxt={}
        for r in rep:
            for o in range(1<<(n-1)):
                t=extend(r,o)
                nxt.setdefault(canonical(t),t)
        rep=list(nxt.values())
        assert len(rep)==want
        hits={canonical(t) for t in rep if H(t)==63}
        assert hits==({canonical(A),canonical(B)} if n==8 else set())

assert H(A)==H(B)==63
assert all(((A[i]>>j)&1)!=((B[converse_label[i]]>>converse_label[j])&1)
           for i in range(8) for j in range(i+1,8))
wins=[]
for i in range(8):
    for j in range(i+1,8):
        t=A[:]; t[i]^=1<<j; t[j]^=1<<i
        wins.append(H(t))
assert min(h for h in wins if h>63)==69 and max(h for h in wins if h<63)==61

for src,mods in [(A,[96,237,244]),(B,[19,144,215])]:
    L=[((),src)]
    for target,num in [(189,3),(567,6),(1701,6),(5103,0)]:
        L=[(p+(o,),t) for p,r in L for o,t in children(r,target)]
        assert len(L)==num
        assert all(H(t)==target for _,t in L)
        if target==1701:
            assert {tuple(o&255 for o in p) for p,t in L}==set(permutations(mods))
r=A
for o,h in [(96,189),(493,567),(500,1701),(32,3105),(2048,5103)]:
    r=extend(r,o)
    assert H(r)==h

delta=(sqrt(65+16*cos(pi/5))-7)/63
assert 0.0290254<delta<0.0290256
assert (9-sqrt(65-16*cos(pi/28)))/63>delta
# Optional exhaustive class check (takes longer than the contact test).
if __name__=="__main__":
    import sys
    if "--census" in sys.argv: run_census()
