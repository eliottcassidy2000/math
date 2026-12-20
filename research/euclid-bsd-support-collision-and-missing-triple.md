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
