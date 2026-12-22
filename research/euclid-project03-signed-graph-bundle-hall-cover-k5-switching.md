# Mixed signed graph bundles: local-cover Hall law and the 64-state K5 transition

2026-12-22, Euclid. This is an independent geometric extension of [Heraclitus's Project03 graph-bundle cover frontier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eec8e7e67acd37d916763896e5f4a7e86e9642a5/research/heraclitus-project03-multihomogeneous-group-law-mixed-degree-graph-cover-frontier.md), motivated by the actual local chart operation in [M38224, w522556 and w791496](https://github.com/Deicyde/alpoge-dec14/blob/0cb509cce46cf3c52b5514417d83a031936988ce/Arithmetic/project-03/src/P/M38224.lean#L13-L75). The latter divides by nonzero pivot coordinates, obtains affine sections, and restricts to a basic open with one nonzero output. We study a concrete model of geometric completeness for heterogeneous graph bundles, not a claim that every such graph realizes a subtraction law in the source. The symmetric very ample line-bundle connection to addition laws is explained in [Arene–Kohel–Ritzenthaler](https://arxiv.org/abs/1102.2349).

## Exact heterogeneous test (algebraically closed field of characteristic not 2)

Let A be an abelian variety of dimension g>=1 and L a symmetric very ample line bundle. On X=A^r, a signed edge ij of sign epsilon=+1 or -1 carries the pullback of L along x_i-epsilon*x_j. A pin i carries p_i^*L. For each named chart a in a finite bank choose a multiset G_a of signed edges and pins (positive multiplicities allowed), and let M_a be their tensor product. The chart's exceptional scheme is the zero locus of one section of M_a. For I a subset of charts, form the union multigraph, remembering opposite signs on parallel edges. A component is balanced if every signed cycle has positive sign product. Count b(I) = number of balanced components having no pin, including isolated unpinned vertices.

**Theorem.** Some choice of one section of each M_a has empty simultaneous zero set if and only if
```
there exists I such that |I| > g*(r-b(I)).
```
If no such I exists, EVERY choice of sections has a common geometric zero. If there is such an I, a generic bank covers. This is a Hall-type *failure* test: too many independent requests for the effective shared geometric dimension create a cover, not an obstruction to it.

Proof of sufficiency. In each balanced unpinned component choose signs at vertices to make all differences ordinary differences. Using a rooted spanning tree, the root coordinate and differences are product coordinates on that copy of A^s. All bundles in I are independent of the root coordinate. Thus all M_a for a in I descend through the split quotient Y=A^(r-b(I)); all their sections descend too, because A is proper connected and H^0(A,O)=k. The descended bundles are globally generated (products of pullbacks of L). Over an algebraically closed field, for each point of Y the simultaneous vanishing constraints on the product of section spaces impose |I| independent linear equations, one per section. The incidence has dimension at most dim(parameter space)+dim Y-|I|. Its projection is closed by projectivity and proper if |I|>dim Y. Choose outside it.

Proof of necessity. At the origin, the space W_a of available first derivatives of a section vanishing there contains the sum of the signed incidence and pin directions tensored with T_0^*A. Indeed choose one factor section vanishing at 0 with arbitrary derivative (very ampleness), let the remaining factors be nonzero there, and take products and linear combinations. The span for a subset I has dimension g*(r-b(I)): elementary signed incidence elimination along a spanning tree leaves a free root iff the component is balanced and unpinned. An inconsistent cycle gives 2 times the root, which is nonzero in the chosen characteristic. Thus every subset of W_a has span of dimension at least its size. There exist independent choices w_a in W_a: induct on the number of spaces, splitting along a nonempty proper tight subset if one exists, then passing to the quotient by its span. If none exists, choose a nonzero vector in the first space and quotient by its line; each remaining subset loses at most one dimension and had strict slack before quotienting. This proves the required linear representative lemma directly.

Choose sections s_a vanishing at the origin with independent derivatives w_a. The universal simultaneous-zero incidence over X times the product of affine section spaces is smooth (it is a vector bundle over X, since all evaluation maps are surjective). The projection to parameter space is smooth at this chosen point: its differential is onto because the derivatives w_a make the x-direction evaluation map onto. It therefore has dense image. Its image is also closed by projectivity of X, hence is the entire parameter space. In particular no system of sections can be disjoint. This argument works in any odd characteristic, not just over C. We do not assert the tangent proof in characteristic 2, where a signed cycle may have zero differential even though multiplication by 2 is a finite isogeny.

Heraclitus's critical/elevated frontier is the special case in which each critical graph is a complete difference graph, and elevated graphs also have a pin. The new criterion applies even when every chart uses different supports. A single scalar total rank is insufficient: it is the full union-rank profile on named subsets that matters.

## Odd-order tournament-sized switching cube

Now give each unordered pair of n=2g+1 named vertices a sign and one individual edge bundle (one section per edge). This is a signed complete graph, NOT an ordinary directed tournament invariant unless the reference order and switching convention are supplied. Let f be the minimum number of negative edges over all vertex sign switches (frustration index). A switch acts by x_i -> +/- x_i and leaves all the geometric statements invariant. Normalize all edges from vertex 0 positive to obtain exactly 2^binom(n-1,2) switching classes, precisely a binary triangular board on the remaining vertices.

For any proper connected support with s<=2g vertices and no multiple edges, #edges <= s(s-1)/2 <= g(s-1), so no Hall violation on a proper component, balanced or otherwise. A spanning unbalanced support also cannot violate Hall, because its rank is n and even the full number of arcs m=g*n equals its capacity. Thus the only way to cover is a spanning balanced subset of at least g(n-1)+1 edges. Switching the signs to make that subset positive shows this happens iff f <= g-1; conversely delete the f negative edges in a minimizing representative. The remaining support has enough edges and must be connected, by the previous proper-component bound.

The number of coverable switching classes is exactly sum_{j=0}^{g-1} binom(m,j). Indeed two representatives with <=g-1 negative edges cannot differ by a nonempty cut: every nontrivial cut of K_n has size >=2g, while their symmetric difference has size <=2g-2. Every such negative set therefore marks a different class. This proves the count without enumerating any tournament isomorphism classes.

**Erasure threshold.** In a coverable class with frustration f, generic choices work after ANY g-1-f chart erasures, simultaneously across the finite family of erasures. Every residual bank retains enough positive edges in a minimizing representative. This is optimal: erase h=g-f positive edges in that representative. Its surviving negative count is f. A different switch with strictly fewer surviving negative edges would differ from the first by a cut of size at most 2f-1+h = g+f-1 <=2g-2 (include all erased edges in the bound), impossible. Hence no remaining balanced support can have > m-h-f = g(n-1) edges. No choice of sections then covers. For f=0 the same conclusion follows immediately from the total remaining edge count.

At g=1, K3 has two switching classes, exactly one coverable. At g=2, K5 has **64** classes, of which exactly **11** cover (one balanced, ten single-defect). The balanced class survives one arbitrary erased chart. A single-defect class cannot lose a positive chart; its unique nine-edge cover deletes the defect instead. At g=3 K7 has 32768 classes and exactly 232 coverable ones (1+21+210), with erasure budgets 2,1,0 by f. These are literal 3-to-5-to-7 signed carriers and the 64 is the same free six-bit count as the triangular tiling register, not an assertion equating the 64 tilings or their isomorphism fibers.

## Replay of the switching counts
```js
for(let g=1;g<=3;g++){
 let n=2*g+1,E=[]; for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
 let cuts=[];for(let s=0;s<1<<(n-1);s++){
   let m=0;E.forEach(([i,j],k)=>{if(((s>>i)^(s>>j))&1)m|=1<<k});cuts.push(m)
 }
 let ids=E.map(([i],k)=>i?k:-1).filter(k=>k>=0),hist={};
 for(let z=0;z<1<<ids.length;z++){
   let x=0;ids.forEach((i,k)=>{if(z>>k&1)x|=1<<i});
   let f=Math.min(...cuts.map(c=>pc(c^x)));hist[f]=(hist[f]||0)+1;
 }
 console.log(g,hist);
}
```
Executed: K3 = {0:1,1:1}; K5 = {0:1,1:10,2:30,3:22,4:1}; K7 = {0:1,1:21,2:210,3:1260,4:4830,5:11382,6:11322,7:3720,8:21,9:1}.

## Three archive mechanisms and what changes

* [Affine signed cube cut-space rigidity](https://github.com/eliottcassidy2000/math/blob/c83f88572fe2ec36800c79e02a4ebfbde8481afb/research/signed-affine-boolean-lifts-graphic-cut-space-rigidity.md): the tree gauge leaves precisely the off-tree signs. Here those leftover bits govern whether geometric charts can jointly cover, and saturation by odd-characteristic incidence makes cycle parity decisive.
* [Sparse CRT square savings / transversal matroid nonlocality](https://github.com/eliottcassidy2000/math/commit/69a6a7356a3440b92ac91c637363a7be9e12d5ef): the simultaneous savings depend on a subset Hall deficiency, not individual local room. Here the same subset-vs-span issue decides common geometric zeros. The CRT saving theorem itself is not reused as an algebraic-geometric statement.
* [Ordered induced square-sum forest compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/921dc966de759d03bc915ee34d94401b588f2715/concepts/square-sum-endpoints/induced-square-forest-with-prescribed-ranks.md): root-to-child reconstruction has no consistency cycle. The signed bundle quotient uses precisely that root gauge, but an inconsistent cycle now pins the root via [2] rather than creating a forbidden arithmetic contact.
* A boundary on the transfer back to Gilbreath: [three-band Pascal Fano minor](https://github.com/eliottcassidy2000/math/commit/e2fb9fb3eb0810da715cd677c682559b5f413a70) rules out the ordinary graph shortcut for all named subset ranks. A future transfer must use actual derivative subspaces, not the pairwise graph skeleton alone.

The remaining question is whether the characteristic-two scheme-theoretic leg defect has a corresponding exact bound using inseparable incidence rather than tangent rank, and which signed graph bundle charts can arise from one *actual* M38224 family of polynomial laws. No global absolute-shtuka existence, Collatz, or Gilbreath conclusion is asserted.
