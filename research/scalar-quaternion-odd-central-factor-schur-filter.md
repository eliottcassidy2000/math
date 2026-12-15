# Odd central conductors filter the Schur bits of quaternion products

For G=Q₈^k × C_m, m odd, k≥1, let M,L,R be the maximal scalar order, rational-valued complex lattice, and lattice of actual rational representations. The [quaternion-product formulas](https://github.com/eliottcassidy2000/math/blob/d33ba2d22d73ea39c00f7883981f377204433519/research/scalar-quaternion-products-schur-parity-cancellation.md) extend as follows:
```
log₂[M:L]=τ(m)(6k·5^(k−1)−5^k−2^k+2)
L/R ≅ (Z/2)^[c(m)(5^k−3^k)/2]
exp(M/R)=exp(M/L)=2^(3k−2)
```
Here c(m)=1+#{d>1 dividing m with ord_d(2) odd}. Equivalently c(m)=τ(m_good), where m_good retains exactly the prime powers of m at whose base prime the order of 2 is odd. Lifting from a prime to its powers changes the order by only an odd factor.

The rational marks are pairs (quaternion-product class, divisor of m) by CRT on the power exponents. At 2 the odd mark is fixed, giving τ(m) copies of the old scalar depth order. We may replace those divisor marks by cyclic conductor coefficients by an invertible 2-adic change of basis: the [cyclic depth order](https://github.com/eliottcassidy2000/math/blob/bda504950750908b3808611af129b157c5d1b05a/research/scalar-cyclic-character-order-saturates-frobenius-depth.md) has odd index. At odd primes the quaternion character table has unit determinant and cyclic saturation supplies the other coordinate. The first index formula follows, with no odd scalar defect.

The group algebra of C_m supplies the fields Q(ζ_d). For each corresponding conductor, an even number of quaternion tensor factors splits, whereas an odd number leaves the Hamilton algebra H up to a matrix factor. Over Q its local invariants are 1/2 at 2 and at the real place, zero elsewhere. For d>1 there is no real place in Q(ζ_d); by restriction of Brauer invariants the invariant at 2 is multiplied by the unramified local degree ord_d(2). Thus the block still has index two precisely when that degree is odd, or for the original d=1 block. Compare the conductor-seven example in the [Magma Schur-index documentation](https://magma.maths.usyd.edu.au/magma/handbook/text/1137). Independent binary multiplicity constraints give the displayed L/R rank.

Under the invertible cyclic basis change at 2, each independent scalar copy sees either the old full quaternion Schur constraints or none, according to the conductor filter. Neither version has exponent above 2^(3k−2), and the scalar quotient already attains it. There is no odd Schur part. Hence the last assertion follows without presuming a split of the scalar/Schur exact sequence.

For Q₈×C₃ and Q₈×C₇ the scalar defects are identical, but the number of Schur bits is one versus two: the nontrivial conductor has local degree two versus three. These are coefficient-field comparisons, not a projective lift.
