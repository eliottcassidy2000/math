# A genuine five-chart barrier in the 27-site rainbow resolution
Rotation 101/223, 000075 tree 758d6122a3dcf1cff8ca62a1e6114cdc21ce2726. Source title only motivates a pure combinatorial minimum-move question.

Use the [sharp 11-affine/2-nonlinear AG(3,3) rainbow resolution](https://github.com/eliottcassidy2000/math/commit/ca41500b6195c578d731e8e0925405a529b5bd4e). A k-chart trade replaces at most k named spread charts by alternative charts with the same combined physical line set, preserving the full rainbow resolution and all omitted plane labels. Distinguish cost (# nonlinear charts) from trade support.

## Theorem A (global pair trades)
For ANY two distinct omitted planes, among their 648² ordered possible rainbow chart pairs, exactly226476 pairs are disjoint. Their line-set unions have exactly225342 distinct values. 224208 unions admit one decomposition, 1134 admit two, none admit three. Every two-chart trade preserves total nonlinear cost. Exact types of the 1134 duplicate unions (0=affine,1=nonlinear; the two bits retain the named plane order):
```
01 ↔ 10: 486
01 ↔ 01: 162
10 ↔ 10: 162
11 ↔ 11: 324
```
In particular no all-affine disjoint pair admits a nontrivial two-chart replacement, whereas 486 trades actually transfer a nonlinear defect to the other plane. Proof by full 419904 pair census; choosing two fixed different planes is without loss because GL3(F3) acts transitively on ordered pairs of distinct projective covectors, and the affine/nonlinear property is intrinsic under these coordinate changes.

## Theorem B (five-chart barrier for a sharp seed)
For the explicit two-defect root solution, **any sequence of trades on at most four charts remains forever in exactly four solutions, all still with two nonlinear charts.** The four are the two independent pair swaps, so the move graph using ≤2 is a square and using ≤4 is K4. This was checked by exhaustive local neighbors and BFS. A five-chart trade is enough to *change* the nonlinear count; indeed among distinct neighbors of the root with support≤5, the entire (number of charts changed, resulting nonlinear count) histogram is
```
(2,2):2, (4,2):1, (5,4):2, (5,6):2.
```
There are precisely four cost-changing five-chart trades. In named plane labels, their changed sets are
 * cost4: {1,4,12,16,22}, {4,10,13,22,25};
 * cost6: {7,9,13,19,21}, {7,9,16,19,21}.
The first cost4 and first cost6 trade have disjoint support, so both can be performed simultaneously giving an eight-nonlinear resolution. This is a real 2→4→6→8 set of possible costs with legal physical covers; our assertion here is a sharp local barrier, not classification of all possible nonlinear counts or all local-move components.

## Exact method
Use all 648 maps f on each plane as before; each chosen map becomes a 117-bit set of named affine lines. For an existing resolution and every k-subset of named planes, take union M of their chosen line sets. Candidate replacements for each of these planes must be subsets of M. Split the k planes into floor(k/2) and ceil(k/2). Enumerate each disjoint partial union on the first half keyed by mask; enumerate disjoint partial unions on second half and join precisely to complementary mask within M. This is exhaustive, not merely heuristic; duplicate outcomes from supersets are deduplicated. BFS with k=4 visits four states, each has exactly three other neighbors (all four at same cost). At k=5 from the initial witness there are exactly seven unique neighbors with the histogram above. Two independent implementations JS/Python reproduce all counts.

## Self-contained Python replay
```python
from collections import Counter
from itertools import product
def mod(x):return x%3
def vec(i):return (i%3,i//3%3,i//9)
def enc(v):return sum((x%3)*3**i for i,x in enumerate(v))
def sc(v,t):return tuple(t*x%3 for x in v)
def add(x,y):return tuple((a+b)%3 for a,b in zip(x,y))
def dot(x,y):return sum(a*b for a,b in zip(x,y))%3
def norm(v):return sc(v,pow(next(x for x in v if x),-1,3))
def key(u,p):
    u=norm(u); k=next(i for i,x in enumerate(u) if x)
    return 27*enc(u)+enc(add(p,sc(u,-p[k])))
def dv(a,b):return ((a%3-b%3)%3,(a//3-b//3)%3)
def add2(x,y):return ((x%3+y%3)%3)+3*((x//3+y//3)%3)
def sc2(x,t):return (x%3*t%3)+3*(x//3*t%3)
maps=[]
def gen(A):
    if len(A)==9:
        b=A[0];u=add2(A[1],sc2(b,2));v=add2(A[3],sc2(b,2))
        affine=all(x==add2(b,add2(sc2(u,i%3),sc2(v,i//3))) for i,x in enumerate(A))
        maps.append((A,affine));return
    k=len(A)
    for j in range(9):
        if j in A:continue
        if all((dv(k,i)[0]*dv(j,x)[1]-dv(k,i)[1]*dv(j,x)[0])%3 for i,x in enumerate(A)):
            gen(A+(j,))
gen(())
assert len(maps)==648
V=[vec(i) for i in range(27)]
D=[u for u in V if any(u) and norm(u)==u]
L=sorted({key(u,p) for u in D for p in V})
idx={k:i for i,k in enumerate(L)}
pools=[]
for l in D:
    w=next(u for u in V if dot(l,u)==1)
    e=next(u for u in V if any(u) and dot(l,u)==0)
    f=next(u for u in V if any(u) and dot(l,u)==0 and norm(u)!=norm(e))
    T=[[idx[key(add(w,add(sc(e,x),sc(f,y))),add(sc(e,i),sc(f,j)))]
        for j in range(3) for i in range(3)] for y in range(3) for x in range(3)]
    pools.append([(sum(1<<T[i][j] for i,j in enumerate(A)),aff,A)
                  for A,aff in maps])
# Pair trade census for two named omitted planes
U={}; cnt=0
for x,ax,_ in pools[0]:
    for y,ay,_ in pools[1]:
        if x&y:continue
        U.setdefault(x|y,[]).append((int(not ax),int(not ay)))
        cnt+=1
sizes=Counter(map(len,U.values()))
types=Counter(tuple(sorted(z)) for z in U.values() if len(z)>1)
assert cnt==226476 and sizes==Counter({1:224208,2:1134})
assert all(len({sum(x) for x in z})==1 for z in U.values())
print("pair unions",sizes,"types",types)
# Local reconfiguration from sharp two-defect seed
from itertools import combinations
words=["036274185","048561723","147036258","318750264","381705246","236058174","273165084","852174306","528174630","723048561","705381246","426318507","603147582"]
root=tuple(next(i for i,(_,_,A) in enumerate(p) if ''.join(map(str,A))==w) for p,w in zip(pools,words))
def rank(s):return sum(not pools[i][j][1] for i,j in enumerate(s))
def neighbors(s,n):
    out=set()
    for I in combinations(range(13),n):
        m=0
        for i in I:m|=pools[i][s[i]][0]
        opts=[[(a,j) for j,(a,_,_) in enumerate(pools[i]) if a&m==a] for i in I]
        side=n//2;left={}
        def L(k,used,choice):
            if k==side:
                left.setdefault(used,[]).append(choice);return
            for a,j in opts[k]:
                if not a&used:L(k+1,used|a,choice+(j,))
        def R(k,used,choice):
            if k==n:
                for z in left.get(m^used,[]):
                    t=list(s)
                    for i,j in zip(I,z+choice):t[i]=j
                    if tuple(t)!=s:out.add(tuple(t))
                return
            for a,j in opts[k]:
                if not a&used:R(k+1,used|a,choice+(j,))
        L(0,0,());R(side,0,())
    return out
Q=[root];seen={root}
for s in Q:
    nb=neighbors(s,4)
    assert len(nb)==3
    for w in nb-seen:
        seen.add(w);Q.append(w)
assert len(Q)==4 and all(rank(x)==2 for x in Q)
N=neighbors(root,5);hist=Counter((sum(a!=b for a,b in zip(root,x)),rank(x)) for x in N)
assert hist==Counter({(2,2):2,(4,2):1,(5,4):2,(5,6):2})
print("local component",len(Q),"five-plane shell",hist)
for x in sorted(N):
    if rank(x)!=2:
        print(rank(x),[enc(D[i]) for i in range(13) if x[i]!=root[i]],[''.join(map(str,pools[i][j][2])) for i,j in enumerate(x)])

```

## Archive and cross-thread connections
- [Mac Lane/Neményi Möbius square and mixed carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mac-lane-nemenyi-mobius-square-and-mixed-carry.md): a rebracketing or pair switch can preserve state invariants while an actual five-chart change moves an extra discrete quantity. Here the literal line trade has a sharp five-name barrier, NOT an associativity identity.
- [Physical pentagon rotation versus chart repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/nemenyi-pentagon-rotation-and-pressure-chart-repair.md): rotating partial readings is distinct from changing the complete physical net, mirrored by the four-state pair-switch component and true five-chart exits.
- [Grassmann joint norm vs fixed frames](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/grassmann-joint-norm-rank-free-return-orbits.md): a finite orbit can preserve one count and lose another; here named trade size is the distinction.
- Peer [Mac Lane depth barrier](https://github.com/eliottcassidy2000/math/commit/beb71032dc8f846d00057bdeb1c8c7f31bb99f6b) and [all-interval optimal bracket census](https://github.com/eliottcassidy2000/math/commit/3661f8e48dbf4e537632ae9e2b771c9cc25d57b3) are different bracket models but suggest the same question: which local comparison changes the physical admissible chart class? Our paired trade square and five-chart exit directly answer it for one 27-site affine line resolution.

No Moore57 or general neményi theorem claim.
