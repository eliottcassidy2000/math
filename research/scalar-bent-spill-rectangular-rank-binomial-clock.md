# The rectangular spill bound is an eight-phase binomial count

The [rectangular moment bound](https://github.com/eliottcassidy2000/math/blob/9dda610c5e83bcd22450e6e23a5364909e42d8d2/research/scalar-character-bent-spills-rectangular-graded-moment-bound.md) has a closed form. For m≥3 quadratic pairs, its lower bound on spill marks is
```
[x^(m−3)] (1+x)^(2m+2)/(1−x^8)
 = Σ_(u≥0) binom(2m+2,m−3−8u).
```
Equivalently this is **half** the number of length-(2m+2) binary words of weight m−3 mod 8. In particular the bound is (1/4+o(1))·4^m, with exponentially small relative error. This is an asymptotic for the lower-bound certificate, not a sharpness assertion about the optimal integral lift.

## Collapse the opposite-degree ranks

Put d=m−3 and use A_i for the opposite-degree rank with row degree i, for 0≤i≤d. In the source computation, select s split pairs and put i=s+2k. The inclusion rank on the remaining N=m−s pairs is
```
Σ_(u≥0) [binom(N,k−4u)−binom(N,k−4u−1)].
```
Therefore for the coefficients through degree d the generating function of A_i is
```
Σ_s binom(m,s)(2x)^s (1−x²)(1+x²)^(m−s)/(1−x^8)
= (1−x²)(1+x)^(2m)/(1−x^8).
```
The bound A_d+2Σ_(i<d) A_i multiplies this series by (1+x)/(1−x) and then takes degree d, giving the formula.

The eight clock comes from parity of the inclusion coefficient: the admissible separation k−t is a multiple of four, and each whole pair spends two degrees. Under reflection of binomial indices i→2m+2−i the residue class m−3 mod 8 is preserved. No index of that residue lies strictly between m−3 and m+5, so reflection pairs the upper and lower half exactly. The eighth-root filter then gives half of 2^(2m+2)/8 = 4^m/4, with relative error at most 7 cos(π/8)^(2m+2), since every nontrivial frequency has magnitude ratio at most cos(π/8).

The first departure from one binomial coefficient is at m=11 (rank 22): add one to binom(24,8), obtaining 735472. This reveals a precise eightfold symmetry in the scalar spill ledger, not an integral lift or a projective comparison.
