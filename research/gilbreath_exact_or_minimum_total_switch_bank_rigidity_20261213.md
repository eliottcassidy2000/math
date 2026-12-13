# The total-optimal OR switch banks have only two shapes

This classifies equality in the [binom(m,2)+1 total-copy theorem](https://github.com/eliottcassidy2000/math/commit/44b93a886d1783e63782b1bda32405da80e184d8) and relates it to the [maximum-per-bit budget](https://github.com/eliottcassidy2000/abstract-structures/blob/5aa7b687c8b6f68f7753a6cabad26e88e5ad9407/abstract-concepts/or-vacancy-owner-triples-and-degree-coupled-copy-budget.md). The model is the freely chosen single varying prime with exact vacancy count 1+OR, common admissible union, and unbounded gaps. Equality refers to the induced nonempty vacancy subcube partition, not all possible physical placements of residues.

**Theorem.** For m≥4, a partition of the nonzero m-cube attains the minimum total copy count exactly in either of these forms:
1. A linear order of the bits: read the first 1.
2. A linear order on m−3 bits followed by a terminal directed triangle. Use its three singleton-owner cubes and one extra cube making all three triangle bits 1.

Here an arrow i→j means the singleton owner of i excludes j; an induced set is covered by its sink. There are exactly 4m!/3 labelled minimum-total partitions. The smallest possible maximum per-bit budget **among total minimizers** is m−2: the linear order has maximum m−1 and the triangle form has maximum m−2. Thus a smaller peak necessarily costs at least one extra switch overall. For m=2,3 only the linear-order form is total-optimal.

## One unit of slack leaves three cases

Let Q_i own singleton {i}, so its sole positive bit is i. For any cube partition let P_i and N_i count positive and negative occurrences. Use the exact copy dictionary C_i=max(P_i,N_i). Each pair uses at least one owner exclusion by disjointness. Write b for the number of doubled owner pairs, r for all negative occurrences outside the singleton owners, and s=Σ_i(P_i−N_i)_+. Then the total is
```
Σ_i C_i = binom(m,2) + b + r + s.
```
All three terms are nonnegative integers. The cited optimal value leaves exactly one of them equal to one.

### s=1: the two forms

With b=r=0 the owner arrows form a tournament and any added cube is purely positive. There can be at most one, because two such cubes agree at all ones. A cyclic triple is not covered by a singleton owner, so the extra cube, if needed, must have that triple as its precise positive mask. Hence there is at most one cyclic triple. With none the tournament is transitive and the singleton owners partition by the first or last bit according to arrow convention.

With a unique triangle T, any outside vertex has uniform orientation to T: if its orientations were mixed, there would be a cyclic triple using it. The outside vertices are transitive. None can be dominated by T; then T plus that vertex has a sink, yet also belongs to the extra all-positive cube. Thus all outside vertices point into T. This is the terminal triangle. For m≥4 every triangle bit has P_i=2 and N_i=m−2, while the outside order contributes the single unit of positive overage at its source. For m=3 each triangle bit instead has N_i=1, so this case is not optimal. The stated cube partition works because a subset meeting one or two triangle vertices has a sink there, while subsets containing all three use the extra cube.

### b=1: impossible

Let u,v be the doubled pair. The uncovered support {u,v} needs an extra cube; it is purely positive and forces exactly that pair. No other extra cube is possible. Both ordered subgraphs obtained by dropping one of u,v are transitive: every cyclic triple avoiding the pair would be uncovered. Thus u and v insert separately into the same outside order. At least one must be terminal, since any outside vertex below both would own {u,v,w} and overlap the extra cube. If the earliest outside vertex is before both insertions it has N_i=0, contradicting s=0. Consequently one endpoint is before all outside vertices and receives just the single reverse arrow from the other endpoint. It has one negative and two positives (its singleton and the pair cube), again contradicting s=0. Without outside vertices both endpoints have that overage.

### r=1: impossible

Now the owner arrows form a tournament, and the extra cubes are at most one with a single negative bit v and one with none. Each must have at least three positives, since singletons and pairs are already covered. Thus the tournament has at most two cyclic triples.

If the tournament has a source, s=0 forces that source to be v. If there is a pure-positive extra cube it needs positive v to be disjoint from the negative cube, giving P_v≥2 but N_v=1. If there is no such cube, take an uncovered support in the negative cube and add the source v: it is still uncovered by owners but exits the only extra cube.

If the tournament has no source, its first strong component is nonsingleton. The components obtained by joining intersecting cyclic triangles (and retaining isolated vertices) are exactly the strong components. To see this, an outside vertex must orient uniformly toward a triangle or create another one through it. Uniformity propagates along intersecting triangles, and the quotient is transitive: a quotient triangle would itself join three components. A component with just one triangle consists precisely of its three vertices. A component with two intersecting triangles must share an edge: if they intersect only at v, write v→a→b→v and v→c→d→v. Avoiding new triangles through v forces d→a and b→c; either direction on a,c then gives another triangle. Thus the first component is either a triangle or a strong four-vertex tournament with two triangles. All indegrees within it are at most one or two respectively, and there are no incoming arrows from outside it. In the first case all three vertices of the triangle need another positive occurrence, not paid for by one additional negative mark. In the second case the two cyclic triples share two vertices, each needing three positive occurrences including its singleton. At most one can get the additional negative. Both contradict s=0.

## Count and checks

The linear orders contribute m! labelled partitions. The triangle forms add 2 choose(m,3)(m−3)!=m!/3. The respective copy vectors up to permutation are (1,1,2,...,m−1) and the outside chain counts max(1,j), j=0,...,m−4, together with three copies of m−2. Exhaustively checked m=2,...,6 by enumerating the owner tournament and its possible single doubled pair. In the tournament case the ownerless set must be one cube or split into two cubes on the single negative coordinate. The counts by form were (2,0),(6,0),(24,8),(120,40),(720,240); neither of the other slack allocations ever attained equality.
