# Erdős 151: exact max-eleven classification of seven-site palettes

23 Dec 2026. Strengthens [Gauss's sharp max-ten classification](https://github.com/eliottcassidy2000/math/commit/c32df0bc8622ee024be90a6b81766809be86394c) and our [four-shadow max-nine theorem](https://github.com/eliottcassidy2000/math/commit/604305b874a3488f116744689568aa277086d837). This is an exact local seven-site statement, not a general max-eleven or unrestricted Erdős 151 proof.

**Theorem.** For a palette on seven labels of maximum incidence at most eleven, colorability is equivalent to each six-label subset omitting at least two triples. There are exactly 43,652 labelled nonselectors, or 30 up to isomorphism, on this restricted seven-label domain. Every other such palette admits a coloring with four or five monochromatic triples, all omitted.

## 1. One new five-shadow is sufficient

Retain the three explicit four-shadow orbits from the max-nine proof, masks 48824,61112,111988 on the lexicographic 21 edges of K7. Their orbit sizes are 630,630,1260. Add JUST ONE five-mono shadow with edge mask 40572:
    red=03,04,05,06,12,15,16,23,24,34;
    mono triangles={034,234,256,356,456}.
Its relabeling orbit has 1260 elements, so the total certified shadow bank has 3780 members. This new chart does not contain any of the four-shadow patterns.

Suppose F is an omitted family, minimum omitted degree at least four (exactly the incidence-eleven condition), with at least two triples avoiding each fixed vertex. If min degree >=5, Gauss's cited max-ten theorem already gives colorability. If it is four, relabel a degree-four vertex to zero. Its omitted link is one of nine unlabeled graphs with four edges on six other labels. For each such graph project the 3780 shadows to forbidden tail subsets, retaining only those whose entire 0-link is present. Enumerate the 20 remaining triple positions with these forbidden masks, then enforce all six remaining degree demands and two omissions avoiding every vertex.

There are 29,056 shadow-free tail sets across the nine rooted links; 495 satisfy all seven omitted-degree demands. ZERO of those 495 have two omissions avoiding every vertex. Thus any F satisfying both hypotheses contains at least one of the four/five mono-shadow patterns, hence admits a selector. Necessity of the six-site condition is exactly [Euler's six-vertex mixed-corner bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798026333069409).

For completeness the same four-orbit replay on min degree five has 15 link charts, 22,239 tail sets and 42 passing omitted-degree demands, none passing the six-site condition. At degree six it has 21 charts, 6,564 tail sets, zero passing degree demands. So the certificate can be used independently of the max-ten result.

## 2. Exact classification of the nonselectors

The necessary and sufficient obstruction is a six-vertex subset with at least nineteen of its twenty triples allowed. There can be ONLY ONE such subset under incidence<=11: for two different six-sets the five common labels would have 10+10-6=14 incident triples from the union of their complete palettes. Removing at most one face from each subtracts at most two, still 12>11.

Therefore pick the exceptional seventh vertex v uniquely (7 choices). All additional allowed triples through v correspond to an ordinary graph G on the six core vertices, with edge ij meaning vij is allowed.

- If the six-core is complete, its prior vertex incidence is ten, so G is an arbitrary matching: edge counts 0,1,2,3 give 1,15,45,15 choices, total 76, and four unrooted types.
- If it is missing one face T (20 choices), the three vertices of T have prior incidence nine; the other three have ten. Thus G has maximum degree two on T and one on its complement. Conversely every such G is permitted, including the v-incidence cap (at most four edges). The exact graph counts by edge number 0,1,2,3,4 are 1,15,75,142,75 (total 308). Modulo S3 on each shore there are 1,3,7,10,5 types (total 26). These tiny ordinary graph counts are obtained by enumerating 2^15 masks and the 36 degree-shore-preserving permutations.

Hence the nonselector count is 7*(76+20*308)=43652 labeled, and 4+26=30 unrooted. Since the core is unique, there is no double counting across omitted faces/exceptional labels. These are explicit graph families rather than an opaque list of hypergraphs.

## 3. Exact replay

Here is a witness-only Python replay; it checks all min omitted degrees 4,5,6. For larger min degree, the max-nine theorem already settles the case. The two-degree condition is tested directly, not inferred from total omission count.

```python
from itertools import combinations,permutations
def C(a,k): return list(combinations(a,k))
E=C(range(7),2); T=C(range(7),3)
ei={e:i for i,e in enumerate(E)}; ti={t:i for i,t in enumerate(T)}
R=C(range(1,7),2); ri={e:i for i,e in enumerate(R)}
p6=list(permutations(range(1,7))); p7=list(permutations(range(7)))
shadows=set()
for mask,want,m in [(48824,630,4),(61112,630,4),(111988,1260,4),(40572,1260,5)]:
    M=[t for t in T if len({mask>>ei[e]&1 for e in C(t,2)})==1]
    assert len(M)==m
    orb={sum(1<<ti[tuple(sorted(p[i] for i in t))] for t in M) for p in p7}
    assert len(orb)==want and not (orb&shadows)
    shadows |= orb
assert len(shadows)==3780
parts=[]
for s in shadows:
    f=q=0
    for i,t in enumerate(T):
        if s>>i&1:
            if t[0]==0: f|=1<<ri[t[1:]]
            else: q|=1<<(i-15)
    parts.append((f,q))
rt=T[15:]; stats=[]
for k in (4,5,6):
    left={sum(1<<i for i in s) for s in C(range(15),k)}
    reps=[]
    while left:
        a=next(iter(left)); reps.append(a)
        es=[e for i,e in enumerate(R) if a>>i&1]
        left.difference_update(sum(1<<ri[tuple(sorted(p[i-1] for i in e))] for e in es)
                               for p in p6)
    total=valid=0
    for a in reps:
        f=sorted({q for f,q in parts if f&a==f}); small=[]
        for q in f:
            if not any(g&q==g for g in small): small.append(q)
        adj=[[q for q in small if q>>i&1] for i in range(20)]
        deg=[sum((a>>i&1) and j in e for i,e in enumerate(R)) for j in range(1,7)]
        need=[k-d for d in deg]
        def visit(i,s,c,d):
            global total,valid
            if i==20:
                total+=1
                if all(x>=y for x,y in zip(d,need)):
                    valid+=1
                    assert c<2 or any(k+c-(d[j]+deg[j])<2 for j in range(6))
                return
            visit(i+1,s,c,d)
            x=s|1<<i
            if all(x&q!=q for q in adj[i]):
                new=d[:]
                for j in rt[i]: new[j-1]+=1
                visit(i+1,x,c+1,new)
        visit(0,0,0,[0]*6)
    stats.append((len(reps),total,valid))
assert stats==[(9,29056,495),(15,22239,42),(21,6564,0)]

# Six-core attachment graph census
E=C(range(6),2); ei={e:i for i,e in enumerate(E)}
ans=set(); hc=[0]*5
for x in range(1<<15):
    d=[sum((x>>i&1) and j in e for i,e in enumerate(E)) for j in range(6)]
    if all(d[j]<=(2 if j<3 else 1) for j in range(6)):
        ans.add(x); hc[x.bit_count()]+=1
assert hc==[1,15,75,142,75]
oc=[0]*5
perms=[p+q for p in permutations(range(3)) for q in permutations(range(3,6))]
while ans:
    x=next(iter(ans)); oc[x.bit_count()]+=1
    es=[e for i,e in enumerate(E) if x>>i&1]
    ans.difference_update(sum(1<<ei[tuple(sorted(p[i] for i in e))] for e in es)
                          for p in perms)
assert oc==[1,3,7,10,5]
```

## Historical links
- [Catalan shared cycle port](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): the seventh vertex is now a degree-capped attachment port, and the core's omitted face restores three units of capacity.
- [Affine complement omission kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): one extra five-shadow orbit closes a whole new omission slack level instead of enumerating all colorings.
- [Cube staircase reflected carries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-staircase-reflected-carry-divisor-rails.md): the root link separates the fixed staircase from the projected tail, with a named residue constraint at each vertex.

The max-twelve seven-site domain actually has further nonselector patterns not containing K6 minus <=1, based on full minimal-shadow enumeration. Their classification is the next target, not a consequence of this theorem.
