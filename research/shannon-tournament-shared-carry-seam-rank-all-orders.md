# An exact binary-rank criterion for all shared-carry seams

This extends the [three-view rectangular seam](https://github.com/eliottcassidy2000/math/blob/d3d41a6ce9b82ed4e65036b8ceb2921ef2bf10af/research/tournament-third-carry-rectangular-back-edge-law.md) and [two-view module identity](https://github.com/eliottcassidy2000/math/blob/729eebd82b3bc00e40b411e7f6b95066f3757e34/research/shannon-tournament-shared-carry-module-identity.md).

Take r masks of a tournament, using the same edge bank, and label each vertex by its r membership bits. An r-tuple contributes to the signed fair-edge average exactly when the XOR of its named outgoing cuts is zero. Fix the partition of vertices into its even and odd membership shores, E and O, and suppose both are nonempty. Write M for the binary |E|-by-|O| matrix of reverse arcs O→E. Fix a column M₀ and write D for the column-difference matrix M plus M₀ copied to every column. Ranks below are over F₂.

* For r odd, a zero-XOR labeling with these shores exists iff rank M ≤ (r−1)/2.
* For r even, it exists iff rank D ≤ (r−2)/2.

In particular r=3 is a rectangle (rank one), and r=4 allows exactly two possible reverse-neighborhood columns (their difference has rank at most one). The r=2 case lets all columns agree. Distinct columns and actual rank, not just their individual densities, decide the compatibility.

## Proof

Let j be the all-ones vector, and use the usual binary dot product. An arc x→y contributes zero to the cut XOR iff x·y=x·j. Therefore labels within a shore pair to the common parity; across the shores, their dot product is exactly the indicated reverse-arc bit. These statements do not depend on the directions internal to the shores.

If r is odd, j·j=1 and its orthogonal complement H is a nondegenerate alternating space of dimension r−1. Write even labels as e in H and odd labels as j+f with f in H. Within-shore constraints say that the e's span a totally isotropic space and that the f's span another. Both dimensions are at most (r−1)/2: an isotropic space lies in its own orthogonal complement. Cross constraints give M_(e,f)=e·f, proving necessity. For sufficiency, factor M with k=rank M inner coordinates over F₂. Put one factor in the first k vectors of a symplectic basis and the other in their k partners. Pairings within a factor vanish and between the factors give M.

If r is even, choose v to be the actual label of the reference odd vertex. The span of j,v is nondegenerate, since j·j=0 and j·v=v·v=1. Its orthogonal complement H is alternating and nondegenerate of dimension r−2. Every even label is αj+e with e in H; every odd label is v+βj+f. Pairing the latter with v in its own shore forces β=0. The e's and f's again span isotropic spaces. The cross pairing is α+e·f; for the reference column f=0, so α=M₀. The rank of D is therefore at most (r−2)/2. Conversely pick any odd v and realize a rank factorization of D in a symplectic basis as before, putting the reference f equal to zero (use a full-column-rank first factor). Set α to the reference column.

An alternating nondegenerate space has a symplectic basis by repeatedly choosing a pair with dot product 1 and passing to its orthogonal complement. This is the paired-port mechanism: each extra pair of mask bits adds exactly one independent row/column direction.

## Minimal number of shared masks

Let k=rank M. Since D is the restriction of M to sums of an even number of columns, its rank is k−1 exactly when the all-ones row on O belongs to the row space of M; otherwise it is k. Indeed the range drops precisely when the kernel of M contains no odd-weight vector. Thus the least r is 2k in the former case and 2k+1 in the latter (including r=1 for the empty reverse seam). If either shore is empty, a constant label supplies a survivor with one mask.

These are exact feasibility conditions for a named seam, not probabilities under independently sampled masks, nor a statement about prime gaps. They put the [marked cut reconstruction](https://github.com/eliottcassidy2000/math/blob/6d184ce34208a5f54510015f4aa0b36ec29d09a0/research/hardy-tournament-named-cut-fibers-and-private-budget.md) and the earlier named partner versus quotient distinction on the same local rank test.
