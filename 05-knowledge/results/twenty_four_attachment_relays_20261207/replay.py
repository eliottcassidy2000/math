from collections import Counter
from math import isqrt, comb

def square(x):
    return isqrt(x)**2 == x

def square_core(n):
    return [0]+[sum(1<<j for j in range(1,n+1) if i!=j and square(i+j))
                for i in range(1,n+1)]

def paths_by_use(rows, root):
    ans=Counter()
    def visit(last, used):
        ans[used]+=1
        w=rows[last]&~used
        while w:
            z=w&-w; w-=z
            visit(z.bit_length()-1,used|z)
    visit(root,1<<root)
    return ans

a=square_core(24)
whole=(1<<25)-2
P=[None]+[paths_by_use(a,i) for i in range(1,25)]
assert all(not p[whole] for p in P[1:])
R={(u,v):sum(c*P[v][whole^m] for m,c in P[u].items() if not (m>>v&1))
   for u in range(1,25) for v in range(u+1,25)}
assert sum(bool(x) for x in R.values())==95
contacts={}
for h in range(25,121):
    S=tuple(i for i in range(1,25) if square(i+h))
    assert len(S)<=2
    if len(S)==2: contacts[h]=(S,R[S])
assert len(contacts)==len(set(s for s,c in contacts.values()))==36
passed={h:c for h,(s,c) in contacts.items() if c}
assert passed=={25:10,34:2,40:9,45:3,46:14,47:2,61:3,
                62:4,63:6,77:3,79:4,97:3,99:2}
assert contacts[25]==((11,24),10) and contacts[120]==((1,24),0)

def count_paths(rows):
    n=len(rows); all_=(1<<n)-1
    dp=[[0]*n for _ in range(1<<n)]
    for i in range(n): dp[1<<i][i]=1
    for s in range(1,1<<n):
        for i,c in enumerate(dp[s]):
            if not c: continue
            w=rows[i]&~s
            while w:
                z=w&-w; w-=z
                dp[s|z][z.bit_length()-1]+=c
    return sum(dp[all_])

def make(q, sa, sb):
    rows=[0]*(2*q)
    for i in range(q):
        for j in range(q):
            if 0<(sa*(j-i))%q<=(q-1)//2: rows[i] |= 1<<j
            if 0<(sb*(j-i))%q<=(q-1)//2: rows[q+i] |= 1<<(q+j)
            if i==j: rows[i]|=1<<(q+j)
            else: rows[q+j]|=1<<i
    return rows

def attach(rows, outs):
    n=len(rows)
    V=list(rows)+[0]*len(outs)
    for j,mask in enumerate(outs):
        v=n+j
        V[v]=mask
        for i in range(n):
            if not (mask>>i&1): V[i] |= 1<<v
        for i in range(n,v): V[i] |= 1<<v
    return V

def one(rows,mask):
    return count_paths(attach(rows,[mask]))

def co(rows,u,v):
    return one(rows,(1<<u)|(1<<v))-one(rows,1<<u)-one(rows,1<<v)+one(rows,0)

boards={(s,t):make(3,s,t) for s in [-1,1] for t in [-1,1]}
assert {count_paths(B) for B in boards.values()}=={45}
U,V=boards[1,-1],boards[-1,1]
assert all(one(U,m)==one(V,m) for m in range(64))
assert {co(U,i,3+j) for i in range(3) for j in range(3) if i!=j}=={-24}
one_only={}
for change in [(-1,-1),(1,1)]:
    one_only[change]=[(m,one(U,m),one(boards[change],m))
                      for m in range(64)
                      if {one(U,m),one(boards[change],m)}=={93,95}]
assert all(one_only.values())
pairs={}
for q in [3,5,7]:
    X,Y=make(q,1,-1),make(q,-1,1)
    pairs[q]=[count_paths(attach(Z,[1,1<<(q+1)])) for Z in [X,Y]]
assert pairs[3]==[305,297]
print("G24 successful heights:", passed)
print("Double-bank singleton probes for q=3,5,7:", pairs)
print("Single triangle toggle witnesses:", {t:q[0] for t,q in one_only.items()})
