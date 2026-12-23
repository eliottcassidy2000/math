# Rank-four equianharmonic capacity at every odd prime and every precision

**Theorem.** Fix plane rank four and require every quartet to have cross-ratio annihilated by x²−x+1. Let C(p,k) denote the sharp number of shores over Z/p^k, p odd. Then

```
p=3:  C(3,1)=7, C(3,k)=6 for k≥2.
p=7:  C(7,1)=8, C(7,k)=7 for k≥2.
other odd p:
       C(p,k)=8 if (−7/p)=+1, and 7 if (−7/p)=−1.
```

All capacities after the first precision are attained over Z_p itself. Over R the maximum is six, over Q five. Together with [the earlier 5/8/9 global/dyadic/binary theorem](https://github.com/eliottcassidy2000/math/commit/ceb9f470674e5fc10c54e678ea4d3ba23480cb67) this supplies an exact rank-four local clock instead of a single local-vs-global example.

## 1. Reduction to traceless two-square marks

As in the earlier proof, normalize the first five shores using the Hurwitz algebra. At odd p, the Hurwitz order splits over R=Z/p^k as M₂(R). Here is an elementary certificate of the split: choose a,b with a²+b²=−1 modulo p by the intersection of two sets of size (p+1)/2, then lift the equality to Z_p using a nonzero partial derivative. Take i=[[0,−1],[1,0]], j=[[a,b],[b,−a]], k=ij. The four matrices I,i,j,k have trace Gram matrix diagonal (2,−2,−2,−2), a unit determinant at odd p, so they form an R-basis. They satisfy the quaternion relations, giving the claimed algebra isomorphism (the Hurwitz half-sum is allowed since 2 is a unit). A rank-four free module for M₂(R) is its left regular module: the two coordinate idempotents split it into isomorphic summands via the matrix units, each free of rank two over this local ring. Equivalently the two idempotents are projections of a free module and their isomorphic images have total rank four.

Every extra slope C(z) beyond the normalized five is now given by the same quaternion formula from the previous proof, with z an arbitrary two-square matrix acting on the right, satisfying z²=5I; every distinct pair obeys zw+wz=2I. Since 2 is a unit, all those formulas and their converses hold over R.

If at least two extra slopes occur, all z must be traceless. First prove it modulo p: a non-scalar 2-square matrix with square 5I has minimal polynomial x²−5 and trace zero. A scalar z=cI would force w=c⁻¹I (since c²=5 and 2 invertible), which would imply 25=1. For p≠2,3 this is impossible; at p=3 scalar z is already impossible because 5 is nonsquare. Thus every z is non-scalar modulo p, hence cyclic over R by lifting a cyclic vector, and its relation x²−5 is precisely its monic characteristic polynomial there. This proves the traceless assertion, including at p=5.

Write z=[[a,b],[c,−a]], so z²=(a²+bc)I. The symmetric half-anticommutator on this free rank-three module has Gram matrix Q=diag(1)⊕[[0,1/2],[1/2,0]], determinant −1/4. For l extra slopes, their Gram is 4I_l+J_l; its determinant is 4^(l−1)(l+4). Since for l=4 the determinant is 512, a unit at EVERY odd prime, four extras cannot occur even modulo p (four independent vectors in three-space). Thus C≤8 in all odd characteristics.

## 2. Regular primes and the determinant-seven threshold

For two extra slopes the Gram determinant is 24. At p≠2,3 it is a unit. Every nondegenerate binary quadratic form over F_p embeds in the traceless three-space: choose a nonzero scalar for the orthogonal complement so the determinants have the same square class. Nondegenerate forms over F_p are classified by determinant square class: diagonalize and use that a nondegenerate diagonal binary form represents every nonzero scalar, by intersecting two shifted square sets of size (p+1)/2. Induction extracts leading coefficients 1 and reduces to the last square class. The isometry lifts over Z_p: an error p^k E in a Gram matrix can be corrected by right multiplying the basis by I−p^k G⁻¹E/2 modulo p^(k+1), where G is the target Gram. Thus two extras exist integrally at all these primes.

Three extras would be a square 3×3 coefficient matrix L with LᵀQL=4I₃+J₃. Taking determinants gives

    det(L)^2 = −448 = 64·(−7).

For p≠2,7 this holds iff −7 is a square modulo p, and that condition is also sufficient by classification and lifting of forms just proved. For p=7 the determinant condition fails modulo 49, since the right side has 7-adic valuation one. But modulo 7, take two extras z,w (whose Gram is nondegenerate) and v=−z−w. Its square is 12I=5I and both anticommutators are −12I=2I modulo 7. Thus exactly three extras exist over F₇, but only two lift to precision two.

## 3. Prime-three fork already modulo nine

One extra exists at every odd prime: use z=[[0,5],[1,0]]. At p=3, modulo 3, take w=−z: both square to 5I and zw+wz=−10I=2I. Thus at least two extras exist.

They cannot lift to modulo 9. Since x²−5 is irreducible modulo 3, any z over Z/9 with z²=5I is cyclic and conjugate to the displayed companion. Write another mark w=[[a,b],[c,−a]]. The anticommutator condition says b+5c=2; w²=5I becomes

    a²=5−2c+5c².

Modulo 3 the only possible residue is c=2, a=0. At every c≡2 mod3 the right side is 3 modulo 9, not a square there. Thus two extras are impossible at all higher precisions. Three extra slopes are impossible already modulo 3 since their determinant condition requires −7≡2 square. This gives the exact 7→6 fork.

## 4. Real and rational endpoints

Over the real Hamilton algebra z²=5 forces z scalar ±√5. Two such scalars cannot satisfy zw+wz=2, so exactly one extra is possible over R. Over Q there is none. This independently confirms the peer's six-leg local/global theorem and sharpens its finite-prime structure.

## 5. Archived links

* [Quaternion cyclotomic norm signatures and real port budget](https://github.com/eliottcassidy2000/math/blob/aea3f37fa2a12c5833055e84af69e47a3a6b542f/research/quaternion-cyclotomic-norm-signature-and-sharp-real-port-budget.md): the signature distinction is now the exact rational/real/local capacity difference, not a speculative analogy.
* [Hodge codimension-four quaternion counterexample](https://github.com/eliottcassidy2000/math/blob/aea3f37fa2a12c5833055e84af69e47a3a6b542f/05-knowledge/results/hodge_codimension_four_sharp_quaternion_counterexample_20261210.md): three traceless directions with a determinant budget carry all extra-leg compatibility.
* [Norm-seven arithmetic quadratic fiber atlas](https://github.com/eliottcassidy2000/math/blob/aea3f37fa2a12c5833055e84af69e47a3a6b542f/05-knowledge/results/norm7_taxonomy_zero_20261026/arithmetic/QUADRATIC_FIBRE_ATLAS.md): here the same number seven occurs as an actual Gram determinant; its odd valuation is an exact precision-two obstruction. The prime-three branch instead comes from a singular conic lifting failure.
* Peer's [ordinary Hurwitz tower classification](https://github.com/eliottcassidy2000/math/commit/8907f8195ac9aab3147ff09b37c365b1be2cb7b4) has a separate stabilization clock; the present capacity cut occurs already at the second precision, despite unrestricted higher-dimensional matrix wildness.

This completes the odd-prime rank-four uniform-capacity law, not a general arithmetic shtuka construction, nor a claim about all pairwise complementary banks.
