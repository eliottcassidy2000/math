# Three linear ports distinguish the Latin sheets, but extension to F4 erases the count signal

**PROVED (finite observation).** The [dihedral/quaternion Latin tournament](https://github.com/eliottcassidy2000/math/blob/7ae56c61cfc729c23f46d8ebd724d43b2a7fac88/research/heraclitus-latin-tournament-nonabelian-return-invisible-to-all-smith-tests.md) has identical additive Smith data, and it takes four named permutation ports to separate the normalized solution counts. Replace permutations by invertible linear maps on a named F_q frame. The normalized ordered return count is then |Hom(G,GL_n(F_q))|.

- In **odd characteristic**, these counts agree in *every* dimension.
- For q=2^f, they agree in dimensions 1 and 2. In dimension 3 they differ exactly when f is odd. At q=2 the total counts are **316 versus 148**. At q=4 they are both **39,376**.
- This is a statement about the number of solutions, not equality of the ordered solution sets or equivalence of the group laws.

## Characteristic two: a Frobenius-parity cut

Every noninjective solution factors through the common C2² abelianization, because each nontrivial normal subgroup contains the central involution. A 2-group acting on F_q^n fixes a nonzero vector: the number of nonzero vectors is odd and nontrivial orbits have even sizes. Apply this to successive quotients to get an invariant full flag. For n≤2 the image lies in a conjugate of the elementary abelian upper-unitriangular group, so there is no faithful solution.

In a full flag in dimension 3 write the images of the generators as A=(a,b,c), B=(d,e,g), in upper-unitriangular coordinates (12,13,23). The square of A has only the central entry ac. Faithfulness forces ac≠0, so A is regular unipotent and fixes exactly one complete flag (the kernel filtration of A−I). The conjugation relation needs ag+dc=ac. For D8, B²=1 adds dg=0; the only outer-coordinate possibilities are (d,g)=(a,0) or (0,c). For Q8, B²=A² instead requires dg=ac, so writing d=at gives t+t^(-1)=1. This has two roots exactly when F_q contains the primitive cube roots, that is when f is even. Both b and e are free. All these solutions are faithful since the central involution is not killed.

There are (q²+q+1)(q+1) full flags. Thus the faithful count for D8 is

    F(q) = 2 q²(q−1)²(q²+q+1)(q+1),

and the Q8 faithful count is F(q) at even f and zero at odd f. Over the binary field there are 21 flags, giving 168 versus zero. Per-flag enumeration through q=16 gives 8, 288, 6,272, 115,200 dihedral pairs, and 0, 288, 0, 115,200 quaternion pairs. This is a degree-two Frobenius orbit in the *allowed target*: the two solutions over F4 are exchanged by binary Frobenius, and neither descends to F2.

For the common nonfaithful contribution, let T=(q²+q+1)(q+1)(q−1) be the number of nontrivial involutions: each is a transvection I+uℓ with one image line L contained in its kernel plane. For a fixed such involution, a commuting nontrivial transvection has image line L' in its kernel plane and its own kernel plane contains L. These conditions are necessary as well as sufficient: equality of the two nonzero rank-one products would force image lines to coincide, at which point both products are zero. If L'=L there are q+1 allowed planes; otherwise there are q possible lines and just the plane spanning L and L'. Each flag permits q−1 scalars. Counting ordered commuting involutions, including identities, gives 1+T[2+(2q+1)(q−1)]. This is 148 at q=2 and 9,136 at q=4. Exhaustive enumeration of all 168² ordered pairs of invertible binary 3×3 matrices independently gives 316 and 148.

## Odd characteristic: the entire linear counting test collapses

Each split group algebra over F_q is F_q^4 × M₂(F_q). To see it without assuming that −1 is a square, split by the idempotents (1±z)/2 of the central involution z. The plus algebra is the split group algebra of C2². The minus component is four-dimensional, and maps onto M₂(F_q) by representing the order-four generator as A=[[0,1],[-1,0]]. For D8 use B=diag(1,−1); for Q8 take B=[[u,v],[v,−u]], u²+v²=−1. Such u,v always exist, since the set of squares and the set −1 minus the squares both have (q+1)/2 elements. In both cases B anticommutes with A, and I,A,B,AB form a basis: I,A span the commutant, while B,AB span the anticommutant. The minus component is therefore M₂(F_q). This algebra isomorphism transports actions on the same fixed n-dimensional vector space bijectively by precomposition. No dimension of linear-counting probe in odd characteristic can distinguish the two.

## What transfers to the archive

The [marked pentagon compression forest](https://github.com/eliottcassidy2000/math/blob/d825709044dbcd088e8e30dcd810bb5ecf7b77fd/research/hardy-nemenyi-marked-pentagon-tournament-compression-forest.md) holds the boundary equality pattern fixed while renaming the residue labels. Here the *multiplication* labels are fixed and changing the allowed coefficient field changes which relations can be solved. This is not a prediction about the isothermal pressure connection: it is a finite hostile pair for treating a return count as a complete invariant. Compare the [older central-lift audit](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/05-knowledge/results/cyclic_attachment_lattices_20261023/AUDIT.md), which likewise marks the central coordinate. Keeping the Frobenius fixed-point read, rather than only a count over the split field, resolves this particular loss. For the classical odd-characteristic quaternion matrices see also [Marin's cubic Hecke algebra paper](https://www.lamfa.u-picardie.fr/marin/arts/cubic.pdf).
