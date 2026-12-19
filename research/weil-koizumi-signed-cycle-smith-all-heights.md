# Signed-cycle strip Smith form at all heights

The positive and negative odd-height strip computations in [the positive seam note](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md) and [the reflection-fold note](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md) suggest tracking the marked shift before passing to abstract Smith factors. This gives an all-height extension, including strips with an odd number of physical layers.

Let h=2m≥4 be the base cycle length, n≥1 the height parameter (n−1 physical layers), σ the horizontal seam product, and M either checkerboard biadjacency with all vertical edges positive. Put d=gcd(m,n) and b=n/d. Then

| seam | condition | coker M |
|---|---|---|
| + | all | Z^(d−1) ⊕ Z/b |
| − | b odd | (Z/2)^(d−1) |
| − | b even | Z^d |

Order-one factors are omitted. At odd n this recovers both earlier odd-height computations. At even n, using gcd(h,n) in place of gcd(m,n) can give the wrong ranks. A negative seam has singular heights precisely when v₂(n)>v₂(m), and its first zero determinant occurs at n=2^(1+v₂(m)); the actual board has one less layer. The point is a transition from binary torsion to free generators, not an extra binary valuation on the determinant.

## Proof on a marked shift lattice

Write S for the signed shift with S^h=σ; conjugate by sign switches to place the only possible negative edge at the seam. Present the cokernel of the full strip adjacency using generators on each layer and eliminate successive layers using their unit vertical coefficient. With two boundary layers set to zero the residual presentation is u_n(A), with A=S+S^(-1), u_1=1, u_2=A and u_(j+1)=A u_j−u_(j−1). The Laurent identity is u_n(A)=S^(-(n−1)) G_n(S²), where G_n(w)=1+w+⋯+w^(n−1). Drop the invertible prefactor. The shift S² has two marked cyclic submodules, each with w^m=σ. Thus the complete adjacency cokernel is two copies of Q_n=Z[w,w^(-1)]/(w^m−σ,G_n(w)). The bipartite block shape also gives coker M ⊕ coker M^T, so Q_n and coker M have identical integral invariant factors.

The relation G_n=0 implies w^n=1. Write m=da with gcd(a,b)=1 and choose integers u,v with au+bv=1. In the quotient w^d=σ^u. If σ=+1 this gives w^d=1; conversely w^d=1 implies the two monodromy relations, and G_n=bG_d modulo w^d−1. The basis 1,…,w^(d−1) is free before the one relation bG_d, with G_d primitive.

If σ=−1 and b is even, a and u are odd. Consequently w^d=−1, and conversely w^d=−1 implies w^m=−1 and G_n=0 by cancellation of b alternating blocks of length d. So Q_n is exactly Z[w]/(w^d+1), free of rank d. If σ=−1 and b is odd, raising w^m=−1 to b and w^n=1 to a yields 2=0. The same Bézout step now gives w^d=1, and G_n becomes G_d modulo 2 and w^d−1. Conversely these new relations imply the original ones. Since G_d divides w^d−1, Q_n=F₂[w]/(G_d), of dimension d−1.

For n|N, the uneliminated marked cyclic module has a canonical surjection Q_N→Q_n (identity on w, since G_n divides G_N). Thus the calculation retains a compatible comparison instead of matching abstract dimensions. Example: at h=12, the negative strip at n=3 has two binary slots, whereas at n=12 it has six free generators; Q_12→Q_3 is reduction onto F₂[w]/(1+w+w²). In general, when the negative N board is singular but the negative n board is not, the comparison has kernel (2,G_d) inside Z[w]/(w^gcd(m,N)+1), an integral sublattice of index 2^(d−1). For positive seams with the same d at both heights, the comparison is the identity on the free directions and reduction of the single cyclic slot from N/d to n/d; its kernel has order N/n. At h=12, n=9 the positive and negative groups are respectively Z²⊕Z/3 and (Z/2)². At h=12, n=12 they are Z⁵⊕Z/2 and Z⁶.

## Checks and archive connections

Direct integral Smith reduction of uneliminated M agreed in all 256 boards with h=4,6,…,18; n=1,…,16; and both seam signs. The reduction uses integer Euclidean row and column operations, restarting when the current pivot does not divide a trailing entry.

- [Marked integral lattices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md): the named shift presentation distinguishes a free slot, an order-two slot, and an odd cyclic slot, while an absolute determinant loses all post-singularity information.
- [Period vs cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md): the retained period is halved by the two-step update, and the seam tells whether coming back with opposite sign gives an integral relation or a binary collapse.
- [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md): the height comparison preserves the named w-address via a quotient, not by matching dimensions or interpreting the synthetic height clock as an actual dynamical trajectory. No absolute arithmetic gluing is claimed.
