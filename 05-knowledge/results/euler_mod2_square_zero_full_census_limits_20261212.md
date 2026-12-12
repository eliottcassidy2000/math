# The nonzero-diagonal sector changes the mod-eight rootability limits

The [alternating-target census](https://github.com/eliottcassidy2000/math/commit/a6c285fafeae53f30747f93463f19064c8f47c98) has a mod-eight split. Allow all symmetric square-zero targets in the original labeled F2 basis, including nonzero diagonal. The limiting fractions admitting a graph root are instead

| Order n | Fraction |
| --- | --- |
| n=1,3 mod 8 | 1 (in fact every target) |
| n=5,7 mod 8 | 0.262487745846... |
| n=0 mod 4 | 0.334913077212... |
| n=2 mod 4 | 0.380737449656... |

In even order the mod-eight distinction disappears in the limit. The two formerly different top-layer mechanisms cancel exactly after the containing-c and avoiding-c masses are put on the same deficiency scale.

## Exact finite counts

Let r be the rank of the target, q=n-2r and s=r mod 4. To specify a symmetric square-zero target, choose a totally isotropic image I and a nonsingular symmetric form h on I; the dot product identifies V/I-perp with I*, and h gives the target map from I* to I. Let L(M,r) be the number of isotropic r-spaces in a symplectic 2M-space:
    L(M,r) = product_(i=0..r-1) (2^(2M-2i)-1)/(2^(r-i)-1).

The expression follows by successively extending an ordered isotropic basis and dividing by the basis count. At n=2m+1 the number of image choices is L(m,r). At n=2m there are L(m-1,r-1) containing the characteristic vector c, and 2^r L(m-1,r) avoiding it. Use zero for out-of-range subspace dimensions. The latter formulas are the projection to c-perp/<c>: a subspace avoiding c is a section with 2^r choices.

The counts of nonsingular alternating and nonalternating forms of rank r are E_r=|GL_r(2)|/|Sp_r(2)| for even r (zero for odd r) and N_r=|GL_r(2)|/|O_r(2)| for r>0. Take E_0=1,N_0=0. The orthogonal group size is |Sp_(r-1)(2)| for odd r, and 2^(r-1)|Sp_(r-2)(2)| for positive even r. In the even formula choose the image of a norm-one companion to the characteristic vector (2^(r-1) choices) and act on the remaining symplectic complement.

For the denominator multiply the image count by E_r+N_r. For the numerator use these retained form weights, by [the fixed-basis table](kaczynski_marked_nilpotent_square_and_gilbreath_joint_axes_20261212.md):
* Odd order: retain all forms iff q>=s.
* Even, image avoiding c: retain E_r iff q>s and N_r iff q>=s.
* Even, image containing c: retain E_r iff q>=s. Retain a fraction (2^(r-1)-2)/(2^r-1) of N_r if r is even and at least four and q>=s, and none otherwise.

For the last weight, in a nonalternating even form, the nonzero isotropic vectors other than its characteristic vector number 2^(r-1)-2. Changing the basis uniformly sends a fixed nonzero mark to a uniform nonzero vector for this test. Thus the same formula applies without choosing a special embedding of I. Sum the weights over r. For n=2,4,6 this gives respectively 1/2, 7/20, and 226/752 (rootable/all targets).

## Limiting weights and the compensation

Write P_j=product_(i=j+1..infinity)(1-4^(-i)). The standard product orders above show that N_r/2^(r(r+1)/2) tends to a positive constant independent of parity, and E_r/N_r tends to zero. The finite products stay within constant factors of their limiting prefactors, so the quadratic tails below justify passage to the limit by dominated convergence.

For odd n=2m+1, use rank deficiency j=m-r. Up to a common factor the weight tends to w_j=2^(-j(j+1)) P_j. This follows by multiplying the exponent in L by the exponent in N_r; the exponent is m²+m-j(j+1). Only j=0 can be lost, and it is lost for m=2,3 mod 4. Thus the nontrivial limit is 1-w_0/sum_j w_j.

For even n=2m define u_j=2^(-j(j+2)) P_j and U=sum_j u_j. The containing-c layer of deficiency j has limiting weight u_j. The avoiding-c layer at deficiency j+1 has weight u_j/2, with the same common factor. Hence total weight is 3U/2. Avoiding c, everything is accepted except that m=0 mod 4 loses its first layer u_0/2. Containing c, the accepted mass is half the sum of u_j over j congruent to m mod 2, *excluding j=0 when m=2 mod 4*. The two even-m mechanisms therefore lose exactly the same u_0/2. The final even limits simplify to

    m even:  (U + sum_(j even,j>=2) u_j)/(3U),
    m odd:   (U + sum_(j odd) u_j)/(3U).

This addresses existence of a labeled root, not the number of possible roots of a typical target.
