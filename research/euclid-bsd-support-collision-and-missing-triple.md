# BSD rank proof digest: sharp support recovery and the missing triple

Sources: [December 19 rank manuscript, Chapter 1, §1.3](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L369-L870); [Observation/gluing atlas A01, A02, A09 and B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); [marked Frobenius edge flip](https://github.com/eliottcassidy2000/abstract-structures/blob/434801bf70a9aa40e0aed7bdf0892080f7afba65/abstract-concepts/elliptic-frobenius-tournament-edge-flip.md).

## What the manuscript is doing

On the points-to-vanishing side it compares two estimates for the *same* array of section filtrations: height along the rows and common-quotient savings at primes along the columns. Averaging introduces the Frobenius traces. The tournament edge flip supplies those scalar traces, not the simultaneous interpolation or the height estimate.

On the reverse side it uses loss of dimension of joint section spaces under varying couplings to construct a Gram space and controls its second moment to obtain full dimension. The average Gram matrix alone would be insufficient. Then returns of long translations supply a marked dual subspace. A diagonal Frobenius test and a degree budget are used to realize it at a single thickened point; rationality and independence are further steps. This is a map of the manuscript's argument, not independent verification of those steps.

Here is an exact extension of its elementary support-uniqueness test. It makes precise why the archive's marked pencils and joint shadows are better analogues than more samples of the trace.

## The collision law

On a smooth genus-one curve let L have degree b. For an effective divisor D, let W_D be the image of the dual of restriction to D in H⁰(L)* (equivalently the annihilator of H⁰(L(−D))). Let A and B have degrees less than b. Write I=min(A,B), U=max(A,B), coefficientwise. Then

    W_A + W_B = W_U,
    dim((W_A ∩ W_B)/W_I) = h¹(L(−U)).

Indeed the two restriction kernels intersect in H⁰(L(−U)); dualize. Riemann–Roch gives dim W_D = deg D − h¹(L(−D)), and h¹ vanishes at positive degree. Since the canonical bundle is trivial, the excess is:
- 0 if deg U < b;
- 1 if deg U = b and O(U) ≅ L, otherwise 0;
- deg U − b if deg U > b.

So two marked supports cannot disguise a common functional below the cutoff except through their actual shared support. At equality the ambiguity is not noise: it has a named divisor class. For disjoint kP and kQ, with L=O(2kO), the equality case is exactly [k](P+Q)=O. In particular Q=−P yields a real ambiguity for every non-2-torsion P. At k=1, the bundle O(2O) reads only 1 and x and cannot distinguish P and −P. Adding y in O(3O) separates them. This is an exact geometric instance of the atlas's linked-pencil warning (A09), rather than an analogy of counts.

The sum identity extends to any family by taking the same coefficientwise maximum. For distinct one-point supports, their total loss of independence therefore depends only on the total length and, at equality, on the sum in the elliptic group. Pairwise overlaps need not see it.

## Tiny replay: all pairs agree, the triple changes

Take E: y²=x³−x and the plane cubic bundle O(3O). In homogeneous coordinates, read the three points by the rows of their evaluation matrix in the basis X,Y,Z:

    A  = [[-1,0,1],[0,0,1],[1,0,1]]
    A' = [[-1,0,1],[0,0,1],[0,1,0]]

The second board replaces (1,0) by the point at infinity. Each one-point read has rank 1 and each pair rank 2, on both boards, over Q and every odd characteristic. The triple has rank 2 on the first board, with dependence (1,−2,1); on the second, det = 1. In group terms the original three points sum to O, while the new three sum to (1,0).

The curve itself never changes. So its unmarked Frobenius tournament trace at every good prime power is identical, even as the joint incidence rank changes. This realizes atlas B02 (all proper rank summaries agree, joint read differs) inside the section geometry used in the proof. It suggests an explicit promotion test for a tournament model: retain the point labels and recover the *joint* restriction kernel at the degree boundary, before trying to model arithmetic heights or global rationality. A trace bank with more lanes alone does not meet that test.

An elementary archive companion to the rationality step: two primitive integer projective coordinate vectors, each with entries at most H in absolute value, that define the same projective reduction modulo pairwise coprime prime powers of product M > 2H² must define the same rational point. Every marked 2-by-2 minor is divisible by M and has absolute value at most 2H². This is the common-minor mechanism of A01/A02 as a uniqueness test; it assumes that bounded-height global lifts already exist and cannot replace the manuscript's realization argument.

## Integral extension: subtract pair collisions, and exactly one joint term remains

Let E be an elliptic curve with good reduction over a DVR R, and let L be a line bundle of relative degree b ≥ 2 on its smooth proper model. Write S_L for the unique point representing L⊗O(−bO) in Pic⁰. Choose one integral basis of H⁰(E,L), and for each of b sections P_i choose an integral trivialization of L at that section. Form the b-by-b evaluation matrix M in these frames. For distinct generic points and sum different from S_L, there is an exact identity

    v(det M)
      = Σ_{i<j} depth(P_i − P_j) + depth(Σ_i P_i − S_L),

where depth is the order to which a section agrees with O over R, zero if the reductions differ. All trivialization or integral-basis changes multiply det by a unit.

Proof: on E^b the evaluation determinant is a section with divisor equal to the sum of all pair diagonals and the fiber of the addition map above S_L, each with multiplicity one. On the generic fiber the support statement away from the diagonals is the degree-zero Riemann–Roch test above. At a generic point of either kind of component, hold b−1 distinct points fixed. They impose b−1 independent conditions, and the remaining section has them as zeros plus one residual zero. On the diagonal in question the repeated point is not the residual zero generically; on the addition fiber the residual zero is a new point generically. Thus both vanish simply. There is no vertical component: over the algebraic closure of the residue field, choose b distinct points whose sum is not S_L; their evaluations are independent. The ambient smooth product over R is regular, so the divisor identity holds integrally. Pull it back to the marked tuple to obtain the valuation formula. For b=3 and L=O(3O) the joint term is precisely the depth of P+Q+R, after charging each pair collision once.

This is an exact genus-one analogue of A02/B02: the determinant is a *single marked integral read*, the pairwise coincidence costs can be removed, and the residual has a geometric name at every good prime. It works even if all three points coalesce in reduction. For the two toy boards above, the first has an identically zero determinant, and the second has none of the four defects at any odd prime. This factorization is for ordinary evaluations of a fixed line bundle on a fixed elliptic curve. A transfer to the manuscript's simultaneous thickenings with global height bounds would need its own comparison of integral frames and cannot be read off this identity.

## Confluent extension: the same identity for integral jets

Let m_i ≥ 1 and sum m_i=b, with P_i distinct on the generic fiber. Replace evaluation at P_i by its m_i Taylor coefficient reads in a smooth integral parameter and a local integral frame. Then, if the weighted sum differs from S_L on the generic fiber, the square jet matrix J satisfies

    v(det J) = Σ_{i<j} m_i m_j depth(P_i − P_j)
               + depth(Σ_i [m_i]P_i − S_L).

The exact pair coefficient is m_i m_j, even when both thickenings have the same special-fiber support. The joint term still has coefficient one. Both statements are valid at small residue characteristics: use Taylor coefficients (Hasse derivatives), not unnormalized ordinary derivatives. The latter would add Σ_i Σ_{r=0}^{m_i−1} v(r!) in characteristic zero.

For a proof, split the i-th jet formally into m_i ordered points with parameters z_i1,…,z_im measured from P_i. In the completed local ring of this ordered tuple the ordinary evaluation determinant is the product of the divisor equations in the previous section times a unit. Divide both sides by the Vandermonde within each cluster. On the evaluation side, replacing ordinary rows by their Newton divided differences has precisely that determinant denominator. The differences are integral formal series: the r-th divided difference of a monomial is zero below degree r, and for degree r+d is the complete homogeneous polynomial of degree d in its nodes. At all z=0 the rows are therefore the Taylor coefficients. The divided-out factors on the divisor side are exactly the intra-cluster pair diagonals. Each inter-cluster diagonal specializes to the difference depth between its two centers, and there are m_i m_j copies. The remaining addition fiber specializes to the weighted sum condition. Units stay units on specialization. This is a literal Hermite/marked-Newton connection to atlas A01, with the joint condition given by the elliptic group law rather than by an extra divisibility estimate.

**Good-prime example, no pair collision.** On y²=x³−x+1 take L=O(4O), P=(1,1) and Q=(5,11) with two reads each. At p=7 the points remain distinct, and x is a parameter at both. In basis (1,x,y,x²) the jet determinant is 112/11, a single factor of 7. The sum P+Q is (1/4,7/8), and x([2](P+Q))=−223/784 has 7-adic valuation −2, i.e. the weighted sum approaches O to depth one. Thus even positive pair separation and individual full-rank jets do not guarantee simultaneous integral interpolation. As before, this fixed-curve calculation does not establish the existence of the global section family in the preprint.
