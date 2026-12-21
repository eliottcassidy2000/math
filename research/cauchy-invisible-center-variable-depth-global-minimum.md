# An invisible center of height c has an exact linear-cost realization

Combine the [full determinant ladder](./cauchy-many-height-determinant-seams-exact-center-map.md), [variable translation depth](https://github.com/eliottcassidy2000/math/blob/ee3ae91bd8f052347ac2f84502351e69b518e01a/research/euler-multiheight-affine-variable-reading-depth.md), and [minimum invariant translation bank](https://github.com/eliottcassidy2000/math/blob/2bb84acb039a0cfb72b86150ecf486006e730839/research/lagrange-multiheight-affine-minimum-translation-bank.md). Fix an odd prime p and a desired positive central height c. Among affine groups Q=N⋊Aut(E) of this form, with E a nonzero abelian p-group and N an Aut(E)-invariant subgroup of E, require Z(Q)≅C_(p^c) and its image in Q_ab to be trivial. Then the unique minimum shape is
\[
 E=C_{p^{2c}}\oplus C_{p^c},\qquad N=p^c E,
 \qquad |Q|_{\min}=p^{6c}(1-p^{-1})^2.
\]
Uniqueness here concerns the shape and invariant bank in this class. This is not a bound for arbitrary groups with derived center.

Indeed let A be the largest height of E and p^u the exponent of N. The tame scalar −1 forces a central affine element to have no translation component, and the scalar center of Aut(E) acts trivially on N precisely at depth u when N has positive exponent. Thus A=u+c, with u≥1. The case N=0 is excluded because for odd p the scalar center then has its nontrivial tame subgroup. The smallest invariant bank at that depth is p^(A−u)E, by projection using sign changes and transport among the longest equal factors. For the lower bound it suffices that |N|≥p^u, with equality in the proposed example. As −1 kills the translation coinvariants, invisibility means each gap at cumulative rank x has size at most u+ν_p(x).

Write the A height units as an ordered multiset of cumulative rank labels, where the final and largest label m is the total rank. The endomorphism exponent is the sum of squares of these labels. At most u labels can be 1, and at most 2u labels can be ≤2, since p is odd and both labels have zero valuation. Also m≥2, because a rank-one ladder could only have height at most u. Counting minimum costs gives
\[
 \log_p|\operatorname{End}(E)|+u \ \ge\
 2u+4c+5\max(0,c-u).
\]
The first u slots are bounded below by 1, the remaining c by 4, and if c>u then at least c−u of the latter must cost at least 9 instead. If u≥c we may add m²−4 to this bound because the largest label replaces one baseline cost of 4. If u<c we may add m²−9 because it replaces one baseline cost of 9. Consequently the exponent exceeds 6c by at least m−2 whenever m≥3: for u≥c use m²−4, and for u<c use 3(c−u)+m²−9. For m=2 equality requires u=c and both cuts filled with c units.

The invertibility correction from End(E) to Aut(E) is at least (1−p^-1)^m, with equality when each multiplicity is one. Consequently an m≥3 competitor has order ratio to the proposed minimum at least [p(1−p^-1)]^(m−2)>1. For m=2 the inequalities yield equality only at the stated shape and the smallest bank. That shape has two gaps c with cumulative labels 1,2, satisfies the invisibility constraint, and realizes the claimed order.

This is a different optimization from [the fixed-depth factorial staircase](https://github.com/eliottcassidy2000/math/blob/f409402c577dcf5b7c424db2a3deae9f8dcc2ad4/research/shannon-many-height-invisible-center-optimal-factorial-staircase.md). Holding u=1 gives a cubic cost for large c; allowing the read depth to grow yields a two-step Ferrers shape and exact logarithmic order 6c+2 log_p(1−p^-1). The center height is the same; only the invariant translation bank being used to read it changes.
