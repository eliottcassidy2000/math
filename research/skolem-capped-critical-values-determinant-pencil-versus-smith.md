# Compute capped critical charges without individual critical points

For the [capped critical-value guard](https://github.com/eliottcassidy2000/absolute-shtuka/blob/37d24758fc96c1a0430c7d134b1945c376e28612/research/skolem-capped-critical-values-integral-deformations.md), the [residual face test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d91cf50c2589f89db9d79d1f8280a96fa090b38/research/skolem-derivative-slopes-capped-critical-value-test.md) often avoids Puiseux lifts. Here is an exact fallback that also covers residual collisions.

Over R=k[[t]] in residue characteristic zero, take H monic of degree D≥2 and write M for multiplication by H in the free derivative quotient R[z]/(H'/D), of rank n=D−1. Then the capped sum C(a)=Σ_i min(a,ν(H(r_i))) equals the Gauss valuation in Y of det(M−t^a Y I). Over a splitting field the eigenvalue list is H(r_i), including multiplicities, even when the quotient has nilpotents. The product formula proves the valuation identity. The result works for a unit leading coefficient after normalizing H' by its own leading coefficient.

One can therefore compute this number with no roots and no formal Y in the implementation: choose **D distinct rational numbers** y_j, reduce M modulo t^(an+1), and return the minimum of ν(det(M−t^a y_j I)) at these evaluations. The first nonzero coefficient in t of the determinant is a nonzero polynomial in Y of degree ≤n, so it cannot vanish on all D residue points. The leading Y^n gives the bound C(a)≤an, which explains the finite truncation. An alternative is one scalar y whose residue has algebraic degree >n over k (if such an extension is available). This uniform fallback calculates the charge, not the actual critical point or critical-value phases.

**Why one Smith chart is not enough.** For H=z³+t³z the derivative quotient has z²=−t³/3, and multiplication by H is (2/3)t³ times multiplication by z. In basis 1,z its matrix is
`[[0,−(2/9)t⁶],[(2/3)t³,0]]`.
The Smith exponents are 3,6, but the two critical values both have valuation 9/2. The capped sums at a=4 and a=5 are **8 and 9**, not the Smith-clipped **7 and 8**. Indeed the determinant pencil is simply t^(2a)Y²+(4/27)t⁹. The two off-diagonal entries must stay linked. This is the distinction between the filtration of the matrix as an R-module map and its spectral valuations.

The pointwise fallback does not change the released Skolem recurrence or the proposed arithmetic geometry; it implements a local guard computation.

[Companion reconstruction note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/989fb30ddcb223b0f8f953e30639201de9eaabd7/research/skolem-capped-critical-values-determinant-pencil-versus-smith.md).
