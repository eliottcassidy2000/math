# A Moore-57 bank must break the triple reader in at least 29 matching tables

Euler's marked-grid trace test rules out an exactly invariant reader of dimension seven (and more generally of dimension not divisible by five). Weil's point–block calculation charges individual replacements. The following is a different bound on **how the failures must be distributed between matching tables**. It gives at least **58 individual replacements** into an eight-point triple-preserving template, since any changed permutation differs in at least two positions.

## Centered rooted chart and commutator

At a root, use the 57 branches of 56 leaves. Inversely paired permutations P_ij join distinct branches, and the within-branch diagonal blocks are zero. On the direct sum of the 57 sum-zero slot spaces the leaf adjacency B satisfies B²+B=56I. Indeed in full slot space the extra term is (J_57−I_57)⊗J_56, which vanishes there.

Give each branch a marked slot subspace W_i of the same dimension w, and let Π be the block diagonal orthogonal projection onto their sum. A table ij is called broken if P_ij does not carry W_j onto W_i. Set K=BΠ−ΠB. Its only nonzero blocks are exactly those broken tables, and it obeys BK+KB+K=0 by commuting the quadratic identity with Π. Let S be the set of branches incident to broken tables and s=|S|. Write D=B[S,S] and C=B[outside,S]. Reading outside rows of the commutator equation gives CK[S,S]=0. The original quadratic equation gives C* C=56I−D²−D.

If no table were broken, the restriction of B to the marked sum would have eigenvalues 7 and −8 and trace zero (zero diagonal blocks). Thus its rank at +7 would be 456w/15=152w/5. For 5∤w a break is compulsory. The bound below in fact applies to any nonempty set of breaks, even when 5 divides w.

## Sparse kernel bound

Suppose v in ker C is nonzero and supported on k branches in S. Let E be these branches. The norm of D[E,E] is at most k−1, since each off-diagonal block is an isometry. On each of the remaining s−k branches, the squared norm of the sum of k isometric images of the components of v is at most k||v||². As a result,
    56||v||² = ||Dv||² + <v,Dv>
             ≤ ((k−1)² + k(s−k) + (k−1))||v||²
             = k(s−1)||v||².
Hence k(s−1)≥56. Apply this to a nonzero column vector of each nonzero branch column of K. Its support is at most the degree of that branch in the broken-table graph. Thus the number of broken tables is at least
    ceil((s/2) ceil(56/(s−1))) ≥ 29.
This is a support bound, not a norm bound. It remains valid if each branch chooses its own reader, and if a different preserving comparison permutation is allowed in every table.

There is a further small-panel exclusion: s must be at least ten. For s≤8, D has norm ≤7, so on ker C it equals 7I if that kernel is nonzero. For s=9, the uncentered 8-regular internal graph is connected: if it had two components, their constant indicators could be combined to be branch-centered because the component sizes per branch are constant along all matchings. This gives an 8-eigenvector, impossible for C* C=56I−D²−D. If its −8 eigenvalue occurred on the centered space, the internal connected graph would be bipartite and the vector would have equal absolute entries (the equality case of the degree bound). The outside readout sums nine signs and cannot kill it, whereas the quadratic Gram identity forces it into ker C. Thus at s=9 the kernel again has D=7I. Now C intertwines the outside and inside projections since all crossing tables preserve the readers. Its Gram C* C, and hence its kernel, are invariant under the inside projection. On its kernel D is scalar. On the orthogonal complement the crossing equation gives C[D,Π_inside]=0, so D commutes there also. This contradicts a broken table.

## Eight symbols example

Label the 56 slots by triples of eight symbols. The seven-dimensional space of functions T ↦ Σ_(i∈T)u_i with Σu_i=0 is preserved by every position permutation induced from the eight symbols. The functions are independent as claimed: comparing two triples with two common positions shows that any u in the kernel is constant, hence zero. A proposed comparison bank preserving this reader can therefore disagree with the true graph in no fewer than 29 whole tables or 58 individual matching edges (116 in the undirected symmetric difference).

For a *marked-edge* exterior grid, use the opposite head's branch as branch zero. Its matches are identities in the grid's column labels, so all 29 failures are in the exterior grid, not in that branch's fixed contacts. If exactly 29 tables break in this normalization, the degree bound forces s≥29. Since the fraction 56/(s−1)>1 for s≤56 (branch zero is untouched), every broken degree is at least two. Thus s=29 and their support is a disjoint union of cycles. This describes a necessary extremal pattern, not an assertion that it is attainable.

The constants can be replayed with:
```js
const lo=s=>Math.ceil(s*Math.ceil(56/(s-1))/2);
const possible=Array.from({length:47},(_,i)=>i+10).filter(s=>lo(s)===29);
if(Math.min(...Array.from({length:47},(_,i)=>lo(i+10)))!==29 ||
   String(possible)!=="29") throw Error("branch budget");
console.log("29 broken tables and a unique touched-branch count at equality");
```
