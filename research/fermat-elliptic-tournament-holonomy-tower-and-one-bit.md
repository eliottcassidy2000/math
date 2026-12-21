# The tournament bank reads a branch tower that all point counts can miss

A finite, forward comparison prompted by [Feng, Arithmetic Tensor Geometry and the Cost of Sharing Information, §§1.3–1.4](https://arxiv.org/pdf/2612.21913v1) and the [older marked elliptic trace card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-quintic-elliptic-trace.md). The tower below belongs to the Frobenius-equivariant three-point branch register, **not** the elliptic curve's group of geometric automorphisms.

## One carrier and three readings

Let E be y²=f(x), with f monic separable cubic over an odd finite field F_q. The three nonzero geometric 2-torsion labels form a set B of roots of f. Let g be Frobenius on B. The intrinsic automorphisms of the pair (B,g) are C_(S3)(g). Each chart over B also has a bank T(B) of eight *labeled* tournaments, six orders and two directed cycles. Its fixed points under g give the following table.

| g | fixed branches | fixed tournament bank | equivariant group | first complete rung, from 0 |
|---|---:|---:|---|---:|
| identity | 3 | 8 | S3 | 0 |
| transposition | 1 | 0 | C2 | 1 |
| 3-cycle | 0 | 2 | C3 | 2 |

An order fixes every label under any surviving permutation. The cycles admit just the rotations; a transposition reverses the edge between its exchanged labels. More generally no finite tournament has an even automorphism group: Cauchy's theorem would give a nonidentity involution, which reverses an edge on one of its two-cycles. So a lone ordinary tournament cannot model either S3 or C2. The bank *with its induced action* avoids the obstruction; the unmarked isomorphism classes alone see a trivial S3 action.

The centralizers follow from the cycle types. S3 is complete because it has trivial center, and any automorphism permutes its three transpositions faithfully, with the conjugation action already attaining all six permutations. The other chains are C2 → 1 and C3 → C2 → 1. Over F_(q^d), replace g by g^d; first-completion rungs follow exact period two or three unless g is trivial. This stabilization across field extensions is separate from the number of ordinary Aut iterations at a fixed field.

## One additional bit is sometimes necessary and always sufficient

Let N=#E(F_q). For odd N no nonzero rational 2-torsion exists, so g is a 3-cycle. If N≡2 mod4, the rational 2-primary part has order two, so g is a transposition. For N≡0 mod4, either a transposition or identity can occur. In that ambiguous sector use one bit: is discr(f) square? The root Vandermonde transforms by sign(g) under Frobenius and squares to discr(f). Hence square means identity and nonsquare means transposition in this sector. Equivalently, check whether an invariant directed triangle exists.

The ambiguity persists even with all extension point counts. Over F5, f=x³+x has roots 0,2,3 and f'=x³+x+2 has just 4. At x=0,1,2,3,4 the numbers of y are respectively (1,0,1,1,0) and (0,2,0,0,1). Both curves add one point at infinity and have N=4, hence the same Frobenius characteristic polynomial and the same point counts over every extension. Yet the first branch tower is complete at rung 0 and the second takes one step. The square-discriminant bit is optimal for this particular supplemental read, in the sense that zero extra bits cannot separate these two cases.

## A gluing tensor that retains the distinction

Take three copies of the marked tournament bank. Put bijections P12,P23,P31 on the seams, induced by branch relabelings. The Boolean tensor marks triples satisfying j=P12 i, k=P23 j, i=P31 k. This is precisely the matching-label restriction from Feng's opening construction, except the three matches must close around a loop. A local change of coordinates makes two seams the identity and leaves their cycle product on the last seam, up to conjugation. Thus the resulting tensor is, after relabeling and discarding unused coordinates, the diagonal tensor on Fix(P31 P23 P12). Every one-party flattening of this contracted tensor has rank 8, 0, or 2 in the three cases. By contrast, each individual 8-by-8 seam has rank 8 regardless of the type. Even the contraction of *two* seams viewed as a map between the surviving open ports is another bijection. Here the *rank after closing* reads the branch automorphism tower; open-rank data cannot.

For nonzero diagonal size m, any local linear restriction from three pair wires of dimensions d12,d23,d31 obeys d12·d31≥m, d12·d23≥m and d23·d31≥m by the three flattenings. Thus total unit-wire log₂ capacity is at least 1.5 log₂ m. This is a lower bound in the specified tensor model, not a statement about arbitrary communication protocols. The zero tensor is a failed matching, not a free nonempty run. No global curve-rank, shtuka, or Chan–Pak claim follows.
