# All real coefficient and threshold realizations of a two-incidence cactus cover

Follow-up to the two-hyperforest theorem and the K4 obstruction, and Hardy's [graph support characterization](https://github.com/eliottcassidy2000/math/commit/399220a4ccf19cb2d0c59678dc8a986a50fe4110). We use the cube-cover perspective of source 000218, previously read. This is a classification of the *actual* marked real row coefficients and levels, rather than merely support existence.

Let G be a connected loopless undirected multigraph, with a labelled binary variable x_e for each edge and one real equation per vertex
  sum_{e incident v} a_(v,e) x_e = b_v,
where all named incidence coefficients are nonzero. Essential means covers the full Boolean cube, and every equation has a private witness.

**Theorem.** Fix the entire coefficient bank a. Essential covers exist exactly when:
1. G is a cactus, allowing length-two cycles of two parallel edges;
2. at each cycle vertex, the two incidence coefficients along that cycle have the same absolute value;
3. for every cycle, the product of oriented sign ratios a_(v,e_in)/a_(v,e_out) is -1.

If these hold, there are precisely 2^B possible threshold vectors b, where B is the number of bridges. This is the exact real threshold family for the given coefficients; no normalization or permutation of the marked variables is used.

## Noncactus obstruction

A theta (three internally disjoint paths between two distinct vertices) has three cycles. For each orientation define the gain along an edge as the ratio of its incidence coefficients at its endpoints; reverse orientation inverts the gain. The three cycle gains cannot all equal -1, because with suitable orientations one is the product of the other two. Take a cycle with gain !=-1 and extend it to a spanning unicycle by adding a forest. The square coefficient minor on those spanning-unicycle variables has exactly two permanent terms: leaf rows force their incident edges and then the cycle has two cyclic matchings. Their ratio is the cycle gain (or its inverse), so their sum is nonzero. In the product of the vertex equations shifted by their thresholds, this permanent is the coefficient of a squarefree monomial of degree |V|. Multilinear reduction on the Boolean cube cannot alter this highest degree coefficient. Therefore that product does not vanish identically, so the equations do not cover. A connected loopless multigraph has no theta exactly when its simple cycles are edge-disjoint: if cycles intersect in more than one vertex without being disjoint blocks, take a path off one cycle joining two of its vertices to form a theta. Parallel triples are included in the same argument.

## Leaf-block reduction, with a marked witness

Root the block-cut tree at any vertex. Prune leaf blocks, retaining their articulation vertex as root of that block. At each step the remaining system must itself be essential.

* Bridge uv with leaf u: its remaining equation is a_(u,e) x_e=b_u. A private witness forces b_u to equal either 0 or a_(u,e). To avoid it, freeze x_e to the opposite bit t_e. Remove u and e, subtract a_(v,e)t_e from b_v. The reduced system covers and retains every other private witness, since every other private witness avoids u. Conversely, attach this bridge to any essential reduced system with either choice of t_e. To make u's private witness, take a private witness of v in the reduced system, then switch x_e away from t_e. It makes u hit and v miss (nonzero coefficient), while no other equation changes.

* Cycle leaf block of length l>=2 attached at v: every other row on that cycle has exactly two remaining variables. A real equation with two nonzero coefficients traces at most two Boolean pairs; if two, they are opposite under global bit complement and their coefficients have equal magnitude. Each nonroot row's trace is nonempty by essentiality. Enlarge a singleton trace to its opposite-pair completion, keeping two-point traces unchanged. Avoiding all these enlarged rows gives exactly two complementary assignments along the chain of l-1 constraints (these are parity constraints between consecutive edge bits).

  Fix all external variables using a private witness of v. Every other external row then misses regardless of the internal cycle bits. The two complementary chain assignments must both satisfy v, so its two cycle coefficients have equal absolute value; their contribution in both is (a_(v,e_in)+a_(v,e_out))/2. If any nonroot row had only a singleton trace, deliberately violate just its enlarged parity constraint, satisfying all other avoidance constraints. This yields two complementary assignments, exactly one of which avoids that singleton. Its endpoint parity is opposite the original chain solution, so its contribution at v is not the center. It makes every equation miss, contradiction. Thus each nonroot row really was a two-point trace, centered at the half-sum of its two coefficients. Avoidance at every vertex of the complete cycle must be inconsistent, equivalently the cycle sign-ratio product is -1.

  Remove all nonroot rows and their cycle variables, subtract the center contribution from v's threshold. The reduced system is essential, since witnesses of retained vertices must avoid the nonroot equations and the center contribution is fixed there. Conversely attach a cycle obeying the conditions, center every nonroot row, and add its center contribution to the root threshold. Every assignment either hits a nonroot row, or the cycle contribution at v equals its center (so the reduced cover applies). Every previous private witness survives by choosing a chain avoidance assignment. For a private witness at any removed nonroot row, start with an external private witness of v and violate precisely that row's avoidance relation. The root contribution then differs from center, all other rows miss, and the chosen nonroot row hits. This proves preservation of essentiality in both directions.

When the last root is reached its empty-variable equation must read 0=0. Hence the recursion is necessary and sufficient, with each bridge contributing one free bit and each cycle none. Different bridge choices produce distinct b vectors: pick a deepest bridge where the choices differ. Its child row has the same contributions from all deeper removed blocks but different nonzero parent-bridge contribution. Thus exactly 2^B threshold vectors.

## Exact replay

Using a separate bit-mask union enumeration of all attainable row levels, require full coverage and a nonempty private-witness set for every vertex. Tested:
- all 4096 coefficient banks on a labeled triangle, each incidence chosen from {-2,-1,1,2}: threshold count exactly 0 or 1 by the two cycle conditions;
- all 4096 coefficient banks on the four-vertex path: threshold count exactly 8;
- 500 pseudorandom coefficient banks on a triangle with a pendant bridge: threshold count exactly 0 or 2 by the cycle conditions.
8692 complete coefficient banks checked, no failures. Test pseudocode:
```python
from itertools import product
def count(n, edges, coeff):
    maps = [dict() for _ in range(n)]
    for x in product((0,1), repeat=len(edges)):
        v=[0]*n
        for (i,j),(a,b),bit in zip(edges,coeff,x):
            v[i]+=a*bit
            v[j]+=b*bit
        code=sum(bit<<i for i,bit in enumerate(x))
        for i,s in enumerate(v):
            maps[i][s]=maps[i].get(s,0)|(1<<code)
    ALL=(1<<(1<<len(edges)))-1
    count=0
    for masks in product(*(m.values() for m in maps)):
        union=0
        for z in masks: union|=z
        if union!=ALL: continue
        ok=True
        for i,z in enumerate(masks):
            others=0
            for j,w in enumerate(masks):
                if i!=j: others|=w
            if not z&~others: ok=False; break
        count+=ok
    return count
```
The proof includes arbitrary nonzero real coefficients and any finite connected cactus, not merely the enumerated integers.

## Archive joins and consequences
The [two-hyperforest bound](https://github.com/eliottcassidy2000/math/commit/aead95dffb9dfd4aac28437b9a27d249b0e947f0) only restricts incidence; the [cycle coupling law](https://github.com/eliottcassidy2000/math/commit/3708a830442f40e0bf67459d7ca7ef4eafb5704e) has true additive independent block costs; the [charged cactus cut polynomial](https://github.com/eliottcassidy2000/math/commit/7eaa83024d6736ff56f72bf628987ab9c05de7f1) keeps one global boundary charge. Here the stronger private witness condition forces exact magnitude matching and sign holonomy around every cycle. If |E|=2|V|-2, then cactus edges satisfy |E|=B+sum l, vertices-1=B+sum(l-1); equality forces B=0 and every cycle length two, since 2(|V|-1)-|E|=B+sum(l-2). Thus graph-incidence extremal cube covers are precisely doubled trees (with the indicated magnitude/sign conditions), not arbitrary two-tree unions. This resolves the equal-support-budget graph case, including multigraphs, not general hypergraphs or arithmetic conjectures.
