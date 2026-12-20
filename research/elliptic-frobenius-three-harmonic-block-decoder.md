# Three harmonics decode Frobenius clock blocks without extension-phase labels

[Euler's phase-locked blocks](https://github.com/eliottcassidy2000/math/blob/e6f1f1547da257f5a61eecc7503b7fd90d4dbd95/research/euler-paley-frobenius-phase-locked-blocks.md) describe the joint local trace law with the extension degree retained modulo 12. There is a small decoder even if the odd degrees are pooled and those phase labels are lost. For ordinary elliptic reductions over the same finite field, it partitions the reductions by their ordinary Frobenius fields and identifies the order of the relative unit within each block using only harmonics 1, 2 and 3. No rank assertion is involved.

Let X_i(n)=a_i(q^n)/(2q^(n/2)). For k=1,2,3 apply the Chebyshev polynomials T_1(x)=x, T_2(x)=2x²−1, T_3(x)=4x³−3x. For each pair, record

    H_k(i,j) = 2 lim_{N→∞} (1/N) sum_{r=0}^{N−1}
                                T_k(X_i(2r+1)) T_k(X_j(2r+1)).

- For distinct Frobenius fields all three H_k vanish.
- For one field, choose both Frobenius roots above the same prime of that field. Write their quotient as ζ of order d in {1,2,3,4,6}. Then let k be the first nonzero record. The pair (k,H_k) determines d:

      d     1      2      3      4      6
      k     1      1      3      2      3
      H_k  +1     −1     +1     −1     −1

Thus the first nonzero harmonic recovers the unit order, not merely a field label. In particular for real-valued normalized trace streams of these ordinary reductions, the zero pattern <0,0,0> cannot come from a single Frobenius-field block. The sign of a nontrivial phase modulo conjugation is not inferred when the order alone fails to determine it.

## Proof

Write α_i/q^(1/2)=exp(iθ_i). Then T_k(X_i(n))=cos(knθ_i). The product-to-sum identity makes H_k the sum of the limiting means of cos(kn(θ_i−θ_j)) and cos(kn(θ_i+θ_j)). For distinct fields both means vanish by the [split-prime valuation argument](https://github.com/eliottcassidy2000/math/blob/865d81d3d7a1f8f76c387bac46395ef8adb24cf6/research/gauss-paley-face-alias-independent-frobenius-phases.md) (passing to odd degrees does not create a torsion relation). For the same field, Euler's argument lets us choose roots with the same ideal, so their relative unit is finite and the sum-angle mean still vanishes: its phase is the square of a nontorsion ordinary phase times a finite-order unit. The remaining average is the real part of the geometric mean of ζ^(k(2r+1)). It is zero unless ζ^(2k)=1; when nonzero the value is ζ^k=±1. Thus k=d/gcd(d,2), with sign minus exactly for even d. Ordinary phases being nontorsion follows directly from their unequal valuations at the split primes over the characteristic.

**Only harmonics 2 and 3 are needed for the full decoder.** They give (1,1),(1,−1),(0,1),(−1,0),(0,−1), respectively, and distinguish all five single-field types from (0,0). Accordingly the optimal subset of the first three is {2,3}. More generally no single k decodes all orders: if k is not a multiple of 6 some unit order remains invisible, and if k is a multiple of 6 all signs are positive except possibly order four, so different orders collide. Harmonic 1 is still the ordinary covariance diagnostic and can be read cheaply where it is informative.

This uses the [phase alias in face reads](https://github.com/eliottcassidy2000/math/blob/865d81d3d7a1f8f76c387bac46395ef8adb24cf6/research/gauss-paley-face-alias-independent-frobenius-phases.md), the [split-anchor histogram inversion](https://github.com/eliottcassidy2000/math/blob/be202a30852225a0109722ea9cc7987d152a3629/research/projective-paley-anchor-histogram-inversion.md) (take a signed moment before quotienting), and the [named Gram viewpoint](https://github.com/eliottcassidy2000/math/blob/fbca6d9a87d93baca21c28052d5051a66667a195/research/elliptic-projective-paley-anchored-twist-gram.md). Here one quadratic and one cubic transform restore the distinctions erased by pooled covariance.
