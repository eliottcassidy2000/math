# Hardy dedicated 000218 session: cactus classification for two-incidence essential cube covers

Source: [note 000218 at pinned revision](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size). Read the complete mathematical TeX (intro, grow, two). Source uses crowded-set growth and doubled-row permanent splitting; Lean not rerun. This independent extension settles Hadamard's K4 two-tree obstruction for every simple graph support, not every hypergraph.

**Theorem.** Let G be a finite connected loopless simple graph with at least one edge. There is one real affine hyperplane per vertex and one Boolean variable per edge; its coefficient in the row at v is nonzero precisely on edges incident with v. There exists an essential cover of the entire edge cube with exactly this support if and only if G is a cactus (each edge lies in at most one simple cycle). For every noncactus, for *all* nonzero real incidence coefficients and every choice of constants, at least 2^(|E|-|V|) boards escape.

## Necessity: actual permanent seams, not just two-forest rank

For each oriented edge uv put r(uv)=a_(u,uv)/a_(v,uv), with r(vu)=1/r(uv). Choose a simple cycle C, then attach a rooted spanning forest to it so the resulting spanning subgraph is connected unicyclic. Its |V| edges give a square row/column minor. The leaf rows force their unique edge in every permanent term; deleting them leaves just the two cyclic matchings. The permanent is nonzero iff the product of r along C is not -1. Conversely any |V|-edge minor admitting a matching decomposes into connected unicyclic components (a bijection of rows to incident columns forces each component to have equal edge and vertex counts); its permanent factors in this way. Consequently every maximum-row permanent vanishes iff *every* simple cycle has ratio product -1, including the vacuous forest case.

A noncactus contains a theta: three internally disjoint paths between the same endpoints. Their oriented ratio products R1,R2,R3 are nonzero. The three cycle products, up to reciprocals, are R1/R2, R1/R3, R2/R3. They cannot all equal -1. Thus at least one full-row permanent is nonzero. Multiply the affine forms minus constants and multilinearize on the cube. Its coefficient on that squarefree |V|-edge monomial is just the permanent; lower-degree terms cannot cancel it. The resulting nonzero polynomial of degree <= |V| on |E| bits is nonzero at >= 2^(|E|-|V|) points: induct on the number of variables by writing f=g+xh. If h=0, double the support of g; otherwise h has degree at most d-1 and each nonzero h assignment gives at least one nonzero value of f. This is the promised quantitative avoidance. In particular every finite simple connected cubic graph is noncactus: a cactus leaf block is either an edge with a degree-one endpoint or a cycle containing a degree-two vertex. K4, K3,3, Petersen therefore all fail, independently of local triple/pair type.

For a disconnected graph with at least two nonempty components, a cover must have at least one component covering its own cube, because variables are disjoint. Hence a cover cannot be essential across all components.

## Sufficiency: exact block gluing

On a bridge block xy, x_e=0 and x_e=1 form an essential cover with correct support. On a cycle use equations x_(i-1)+x_i=1 (avoidance means equality) at all but one vertex, where use x_(i-1)-x_i=0 (avoidance means inequality). Avoiding every plane would require exactly one inequality around a cycle, impossible. For each vertex, reversing just that desired relation makes the cycle parity consistent; thus it has a private witness and the cover is essential.

Glue two blocks or already built cacti at one common vertex v. Keep every other equation, and replace the two affine residuals L_v and M_v by L_v+t M_v, where real t!=0 avoids the finitely many ratios -L_v/M_v on the joint cube for M_v!=0. Then the combined equation vanishes exactly when both residuals do. Nonzero coefficients persist because the variable sets are disjoint. Every joint board is covered, since if no other row covers it, both original distinguished rows must vanish. For a private witness at a nonjoint row in the first cactus, take its private board and a private board at v in the second; the new residual does not vanish. The analogous choice works for the other side. Combining two private boards at v gives the new private witness there. Induct on the block tree. The result has one row per vertex and no unused edge. This proves sufficiency for every cactus, not only doubled trees or a particular topology.

The independent signed local result on bridge/cycle gluing also fits the abstract 3->5 ladder: the length of an individual cycle is immaterial for cancellation, while a theta (including three paths of lengths 1,2,2) forces incompatible minus signs. Note that this is a characteristic-zero statement; ratios -1 and +1 coincide in characteristic two.

## Exact replay

Enumerated all connected simple labelled graphs n=2..5 and every assignment of signs to upper-endpoint coefficients, lower endpoint +1. Enumerated all row-to-distinct-incident-edge matchings, summed by edge-set minor, compared nonzero minors to existence of a cycle with even signed ratio parity. 55,894 matrices checked; connected graphs 1,4,38,728; noncacti 0,0,7,366. No mismatch. This is a check of the general analytic proof; the finite check does not assert arbitrary constants give a cover in the cactus case.

```python
from itertools import combinations
from collections import defaultdict
for n in range(2,6):
    E=list(combinations(range(n),2))
    for mask in range(1,1<<len(E)):
        e=[x for i,x in enumerate(E) if mask>>i&1]; m=len(e)
        seen={0}
        for _ in range(n):
            for a,b in e:
                if a in seen or b in seen: seen.update((a,b))
        if len(seen)!=n: continue
        C=[]
        def cyc(s,v,path,used):
            for j,(a,b) in enumerate(e):
                u=b if a==v else a if b==v else -1
                if u==s and len(path)>=3 and path[1]<v:
                    C.append(used|(1<<j))
                elif u>s and u not in path: cyc(s,u,path+[u],used|(1<<j))
        for s in range(n): cyc(s,s,[s],0)
        for sign in range(1<<m):
            acc=defaultdict(int)
            def rec(v,used,val):
                if v==n: acc[used]+=val; return
                for j,(a,b) in enumerate(e):
                    if (a==v or b==v) and not (used>>j&1):
                        rec(v+1,used|(1<<j),val*(-1 if b==v and sign>>j&1 else 1))
            rec(0,0,1)
            assert any(acc.values()) == any((c&sign).bit_count()%2==0 for c in C)
```

## Archive transport

Hadamard's [two-hyperforest budget / K4 census](https://github.com/eliottcassidy2000/math/commit/aead95dffb9dfd4aac28437b9a27d249b0e947f0) supplied the question. Three structurally relevant historical joins: [signed interval forest Smith matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-interval-forest-smith-matching.md) distinguishes tree elimination from cycles; [Bass-Ihara cycle dictionary](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b) retains actual directed cycles, not just dimensions; [Petersen repair Gram rank](https://github.com/eliottcassidy2000/math/commit/ef179f2d4b0b249b2f4fd213f1256b2c9e17786f) suggests higher-rank seam contrasts. Next: one column with three or more incidences destroys the simple two-matching factorization; seek precise hypergraph analogue. No claim about unrestricted Erdős 151, cryptanalysis, or prime adjacency.
