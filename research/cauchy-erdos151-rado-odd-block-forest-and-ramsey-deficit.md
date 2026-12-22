# Erdős 151: independent selection of several odd-block defects, and an exact rank-deficit budget

December 22, 2026. **Proved sufficient class and quantitative partial selector.** This extends [Shannon's ordered link-frustration forest](https://github.com/eliottcassidy2000/math/blob/8e98eb68385c5a1d363f5cfc7a27d78882bfc743/research/shannon-erdos151-ordered-link-frustration-forest-unbounded-pages.md) beyond a single frustrated edge per forward-link component. [Heraclitus's maximal-clique receiver theorem](https://github.com/eliottcassidy2000/math/blob/cc8fb069a9abef02ab33be48d280d761ff43a7f7/research/heraclitus-erdos151-maximal-clique-overlap-degree-three-representative-selector.md) suggests making the receivers actual named alternatives rather than requiring one scalar cap. There is an exact graphic-matroid rank test for those alternatives.

## 1. Several independent defect menus in one forward link

Order the vertices of a finite simple graph G. For every vertex v let L_v be its graph of later neighbors. A phase node is (v,C) for each nonempty connected component C of L_v, including isolated vertices. Assume every nonbipartite block of every L_v can be made bipartite by deleting one edge (no restriction on the number of such blocks in a component, and no bound on triangle pages).

For each nonbipartite block B define the nonempty menu

    D_B = {wx in E(B): B-wx is bipartite}.

Different blocks have disjoint edge sets, although they can share a cut vertex. Choose one edge from each D_B independently. After deleting all chosen edges, every block is bipartite, so the entire link is bipartite: glue its block colorings along the block-cut forest by complementing each adjoining block if necessary. Every chosen edge is monochromatic in any resulting coloring of the residual link (otherwise its original nonbipartite block would be bipartite). Every unchosen edge is bichromatic. In particular the allowed choices are genuinely independent; no assumption concerning the relative colors of the named endpoints is needed.

This includes cactus links with arbitrarily many odd cycles in one component, and links whose odd blocks are dense bipartite graphs with one extra edge.

As in Shannon, let b_v be such a reference coloring of each forward link, and assign edge vw, v<w, color b_v(w) xor z_(v,C(w)). Only the chosen defects require an equation. A selected edge wx of L_v (w<x) gives the binary equation

    z_(v,C(w)) xor z_(w,C_w(x)) = 1 xor b_v(w) xor b_w(x).

The phase **endpoints** of this edge are known before making the choices. The gain on it depends on the eventual local reference colorings, which is why we seek a forest and not merely an arbitrary low-load signed graph.

## 2. The rank test and sharp partial certificate

For each nonbipartite block B, replace every option wx in D_B by a named possible equation edge in the multigraph of phase nodes, from its source phase at v to its later target phase at w. Call the resulting menu E_B. Keep parallel edges distinct when they correspond to distinct physical triangles.

Let M be the collection of all these menus, and let r(F) denote the graphic rank of an edge set F (number of incident vertices minus number of nonempty connected components). Define

    d = max_{J subseteq M} (|J| - r(union_{B in J} E_B)).

The empty selection gives zero, so d is nonnegative. **The largest number of menus that admit representatives forming a forest is exactly |M|-d.** This is the partial independent-transversal form of Rado's theorem; see D. J. A. Welsh's original treatment [Transversal theory and matroids, theorem and corollary](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F01356CBECD75DDB09C199FBCF127380/S0008414X00042735a.pdf/div-class-title-transversal-theory-and-matroids-div.pdf#page=2). Equivalently add d common dummy options of independent free-matroid rank d; the independent-transversal condition then holds exactly by the displayed formula. Selecting every menu uses at most d dummies, and dropping the dummies gives the desired partial forest. The reverse inequality follows by considering any subfamily J.

In particular d=0 is necessary and sufficient for this all-gains forest routing certificate. The test is not an iff for a triangle-free selector: consistent cycles can also solve the actual XOR system.

For a useful reformulation, each E_B is a star, with source phase and a set of target phases. Let P_B be the set of its incident phase nodes. Then d=0 is equivalent to the sparsity condition

    #{B : P_B subseteq X} <= |X|-1

for every nonempty subset X of phase nodes. Necessity follows from a forest's induced rank on X. For sufficiency take any subfamily J, split its candidate-edge union into connected components with phase sets X_i, and apply the inequality separately. Each star belongs to exactly one such component. Sum |X_i|-1 to get the required rank bound. In contrast to a sum of fractional page loads, this bound tracks the actual support of a joint named menu.

**Unrestricted page sufficient class and plateau credit.** Choose a forest representative for |M|-d menus and an arbitrary allowed physical edge for each other menu. For these choices form the reference link colorings in section 1. All equations of the forest can be satisfied whatever the gains, by propagation. Each leftover menu contributes exactly one physical triangle that might be monochromatic. Thus G has an edge 2-coloring with at most d bad triangles. Removing one vertex from each bad triangle (at most d vertices), and adding every ambient edge that lies in no original triangle to the red class, gives a triangle-free red graph on at least n-d vertices. Any independent set in it avoids all nontrivial maximal cliques of the ORIGINAL G: a clique of size two was a standalone ambient edge; any larger original clique fully contained in the independent set would contain a retained triangle, which has a red edge. If a clique meets the removed vertices it is already not contained.

Write H for the minimum independence number of a triangle-free graph. Hence

    beta(G) >= H(n-d)

when n>=d, with beta the largest vertex set avoiding all nontrivial maximal cliques. As usual H is nondecreasing (restrict a triangle-free graph to fewer vertices). So d=0 proves #151, and any positive deficit within a plateau H(n-d)=H(n) also proves #151. If d>n use the vacuous H(0)=0 bound. The rank deficit is sharp for the **forest method**, not a lower bound on the actual number of bad triangles.

A simpler easily checked sufficient criterion: if every menu has at least k distinct target names and each target name occurs in at most k menus, ordinary Hall matches menus to distinct targets. The selected forward-oriented arcs then have indegree at most one and no directed cycle, so again form a forest. For a triangle-free cactus forward link, each odd cycle has at least five edges and at least three vertices owning a forward edge, hence at least three distinct target phase names. Thus target load three suffices, regardless of the number of odd cycles in each source component. This is different from page-three: one target phase may contain arbitrarily many physical edges.

The one-defect-per-component theorem is recovered without any target-load condition: any choice gives outdegree at most one and no directed cycle, hence a forest.

## 3. A sharp obstruction to the method, and why it is not a graph counterexample

Let H be a bouquet of t>=1 odd cycles of common length L>=5, sharing one vertex and otherwise disjoint. Join p independent apices to all of H, and order apices before the H vertices. Every apex has the full H as one forward-link component. The forward links of the H vertices are independent sets (H triangle-free). Therefore each H edge gives its own target phase, and each of the t odd-block menus at each apex offers the same L target names of its cycle. The candidate union is the complete bipartite source/cycle-menu construction with L distinct targets per cycle.

Its rank deficit is exactly

    d = max(0, p(t-1)-tL+1).

Proof: for a chosen subfamily of menus look at each connected component of the bipartite incidence graph on source apices and cycle labels. If it uses a sources and b cycles, its candidate rank is a+bL-1, since all L targets of each touched cycle occur. It has at most ab menus. Its deficit is at most a(b-1)-bL+1. If p<=L every such bound is nonpositive. Otherwise the maximum positive bound comes from all apices and cycles: merging two disjoint components' complete bounds increases the total by a1*b2+a2*b1-1>=1; adjoining unused sources and cycles cannot reduce the upper bound when all p sources are present and p>L. The full set attains the displayed positive bound, and the empty set attains zero.

For t=2,L=5 the exact forest threshold is p<=9, although the fixed-order component already has two odd defects at each apex. At p=10 the rank deficit is one; at p=11 it is two. Yet **every member of this family has a full selector**: use the same reference coloring of H at all apices, the same phase on each apex, and assign each H edge opposite to the common endpoint color whenever its endpoints agree. All triangles contain one apex and one H edge, so every constraint is consistent even when the forest rank fails. This supplies a genuine graph example where cycle gains, not the number of local defects, determine the next frontier.

## 4. Finite replay: the rank formula is checked against exact representatives

The following exhausts subsets and independent partial selections in 1000 seeded star-menu systems, n=3..7 phases and m=1..8 menus. There are 63,750 subset-rank checks; the rank formula and brute maximum agree in all systems. This is a replay of the abstract forest interface, not of all physical forward links.

```js
let seed=15122;let rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n};
function root(p,x){while(p[x]!==x)x=p[x];return x}
function join(p,a,b){a=root(p,a);b=root(p,b);if(a===b)return false;p[a]=b;return true}
function rank(n,menus,mask){let p=Array.from({length:n},(_,i)=>i),r=0;
 for(let i=0;i<menus.length;i++)if(mask>>i&1)for(const [a,b] of menus[i])r+=+join(p,a,b);return r}
function brute(n,menus){let best=0;function rec(i,p,k){
 if(k+menus.length-i<=best)return;if(i===menus.length){best=Math.max(best,k);return}
 rec(i+1,p,k);for(const [a,b] of menus[i]){let q=p.slice();if(join(q,a,b))rec(i+1,q,k+1)}}
 rec(0,Array.from({length:n},(_,i)=>i),0);return best}
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};let cases=0,check=0;
for(let n=3;n<=7;n++)for(let m=1;m<=8;m++)for(let q=0;q<25;q++){
 const F=[];for(let i=0;i<m;i++){let a=rnd(n-1),l=Math.min(n-a-1,1+rnd(3)),T=new Set;
 while(T.size<l)T.add(a+1+rnd(n-a-1));F.push([...T].map(b=>[a,b]))}
 let d=0;for(let s=0;s<(1<<m);s++){d=Math.max(d,pop(s)-rank(n,F,s));check++}
 if(brute(n,F)!==m-d)throw Error('rank mismatch');cases++}
if(cases!==1000||check!==63750)throw Error('replay size');
```

## Three fresh historical transfers

- [November ternary ribbon metagraph odd-cycle packing THM-4952](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16): the ribbon transfer tracks whole collections of compatible cycles in one carrier, not just total cycles. Here block-cut decomposition makes the local menus independent, but the selected global circuit constraints still have to be sparse; the analogous loss occurs at the shared phase port. This uses the documented packing mechanism, not the conjectural ribbon completeness claim.
- [Habiro mixed-sign conductor allocation rooted rainbow forest](https://github.com/eliottcassidy2000/math/blob/b65ef66d084fe51ad0b933315b122d6d58ebeeb5/05-knowledge/results/habiro_conductor_arbitrary_mixed_allocation_rooted_forest_20261210.md): independent coefficient representatives are controlled by graphic rank with a conductor sign register. This is literally the same independent-transversal optimization, with odd blocks instead of conductor colors and phase incidence instead of site incidence.
- [Square-sum rank-preserving forest compiler and distinct edge roots](https://github.com/eliottcassidy2000/math/blob/01f38bc3c7bf1937f648d79d40801d02751ebfd4/research/square_forest_rank_compiler_quartic_rainbow_20261213.md): any named forest can be realized as a square-sum induced graph with prescribed order. Thus every successful phase forest admits a nonconflicting square-sum encoding of its equation edges (not of its arithmetic signs), with distinct root marks. The older compiler describes exactly the geometry on which arbitrary equation gains can propagate.

This folds Shannon's ordered equations and Heraclitus's matching of actual maximal-clique receiver alternatives into the same selection framework. Both distinguish named constraints from a raw occupancy count. The degree-eight local refund attacks a different orthogonal parameter. The unrestricted conjecture remains open, including arbitrary 2-connected links with no single-edge bipartization, inconsistent cyclic gains, and positive deficits across Ramsey jumps.
