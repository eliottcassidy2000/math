# Anchor both extreme skew pairs: quadratic coefficient 3−√5

Refines the [paired-spectrum obstruction](https://github.com/eliottcassidy2000/math/commit/f2cfc63dc62309fe3f922bff066ec4e56f3565cd). In the near-regular n=4k class, one obtains the finite bound
  tr(S⁴) ≥ n³+n+(3−sqrt(5))n²−O(n).
The golden ratio appears again here as a quadratic, not linear, leading-coefficient constraint.

Use G=−S²=B+4W, B=(n−1)I−J+ssᵀ, F=n³+n+32U, c=Σsame C, ||4W||_F²=32(U+k+c), |c|≤U, and Σt²=2k²−c. As previously, all eigenvalues of G are paired.

The normalized constant vector 1/sqrt(n) has Rayleigh quotient exactly 1:
  (1/n) 1ᵀG1=||S1||²/n=||s||²/n=1.
Therefore the bottom two eigenvalues of G coincide at y∈[0,1]. Their squared distance to the corresponding background pair (n−1,−1) is at least (n−2)²+4 (for n≥4 the minimum over 0≤y≤1 is at y=1).

The unit shore vector s/sqrt(n) has Rayleigh quotient
  ||Ss||²/n = (16Σt²−3n)/n = 2n−3−16c/n.
Thus the two largest eigenvalues coincide at x≥2n−3−16c/n. This anchors the top pair beyond the midpoint of its background pair (2n−1,n−1) whenever c/n²<1/32−O(1/n). 

Let d=U/n². If d≥1/32 then 32U≥n² and our bound is immediate. Otherwise for d≤(3−sqrt(5))/32 (the only regime requiring exclusion), c≤U makes x≥2n−3−16dn. This is strictly above the midpoint for sufficiently large n. The top-pair squared spectral distance divided by n² is therefore ≥(16d)²+(1−16d)²−O(1/n). The bottom pair contributes ≥1−O(1/n). As in the previous proof, Hoffman–Wielandt bounds the sum by 32(U+k+c)/n²≤64d+O(1/n). Consequently
  64d ≥ 1+(16d)²+(1−16d)²−O(1/n),
  512d²−96d+2 ≤ O(1/n).
Its smaller root is (3−sqrt(5))/32, the derivative there is nonzero, and so d≥(3−sqrt(5))/32−O(1/n). Multiply by 32n² to obtain the result.

The low score norm fixes a nearly zero skew pair, and the large shore Rayleigh quotient fixes the other pair; neither anchor is present in an abstract paired spectrum. This neither constructs matching extremizers nor proves a Hamilton bound.
