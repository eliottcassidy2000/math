# Local Frobenius lift: a quadratic integer mass cost in a wide clock

**Proved for the fixed shift basis, with integer coefficients and no denominators.** [Gauss's folded binomial](https://github.com/eliottcassidy2000/math/blob/b002adfedd8308fb5e049f327569bc62535f71c6/research/selfridge_fermat_pascal_named_holes_and_rule90_clock_lift_20261214.md) gives the sharp number of taps of the binary nearest-neighbor lift. [Kaczynski's compatible clock lifts](https://github.com/eliottcassidy2000/math/blob/6e074cc49082e34b25cc010dd91184fe3c82865f/research/rule90_arbitrary_stencil_frobenius_lifts_abelian_group_rings_20261214.md) show that exact local data do not assemble into one finite integer two-tap stencil. There is an archimedean price even before that exact global demand.

Put L=2^(r−1), r≥2, and use any odd clock n>L. Let C be an ordinary integer circulant on that clock satisfying the nearest-neighbor congruence C mod 2 and sigma(C)=C² modulo 2^r, where sigma(T)=T². In the natural shift basis, the smallest possible largest absolute coefficient is **L**, exactly. The least possible real operator norm from ℓ∞ to ℓ∞, for signed integer matrices, is bounded by
```
(2 L² + 4)/3  ≤  minimum real norm  ≤  5 L²/6 − L + 8/3.
```
In particular coefficient height is log L and log of the real norm is 2 log L+O(1). There are L+1 nonzero coordinate residues, but merely counting them understates the integer mass by a factor of order L. For a nonnegative path-count representation by ordinary integer shift copies, their number is at least the same quadratic lower bound. This refers to the mark-preserving sum of whole shifts, not arbitrary tournament networks or rationally weighted counts.

## Proof and exact finite minimizer

Oddness makes sigma bijective modulo 2, hence the lift is unique at each precision: an increment 2^j D changes the square by zero modulo 2^(j+1), so sigma alone forces its new digit. Write h for the inverse of L modulo n. The lift is represented by (T^h+T^(-h))^L. Its L+1 terms occupy distinct addresses because 2h is invertible and n>L. The endpoints have coefficient 1. For 1≤k<L the kth coefficient has 2-adic valuation r−1−v_2(k), from the identity binom(L,k)=(L/k)binom(L−1,k−1) and the oddness of the latter factor. Thus for j=1,...,r−1 there are exactly 2^(j−1) coefficients of valuation j.

The exact minimum real norm is the sum of absolute least residues of these L+1 binomial coefficients modulo 2^r. Every integer representative must pay each coordinate separately; independently centering all residues attains that sum. A circulant has this row sum as its induced real ℓ∞ norm (choose signs to attain it in one row). Each valuation-j coordinate costs at least 2^j. Summing gives 2+Σ 2^(2j−1)=(2L²+4)/3. Valuation r−1 costs exactly L; at smaller positive valuations the centered magnitude is at most L−2^j. This sums to the displayed upper bound. The same top digit forces a coefficient of magnitude ≥L, and centering never exceeds L, so the coefficient maximum is exact.

## Odd coefficient primes and the comparison boundary

For prime p put L=p^(r−1), take a clock n prime to p with n/gcd(n,2)>L, and replace sigma by T↦T^p. The same binomial with h=L^(-1) mod n is the unique lift modulo p^r: for A_j=T^(p^(-j))+T^(−p^(-j)), A_(j+1)^p≡A_j mod p, and raising congruent elements to p^j gains at least j digits. The valuation-j multiplicity is (p−1)p^(j−1) for 1≤j≤r−1 by the same binomial identity and Lucas. Consequently the minimum real norm lies between
```
2 + (p/(p+1))(L²−1)   and   (L+1) floor(p^r/2).
```
Thus for each fixed p the quadratic integer mass persists. The prime-to-p restriction matters: this does not bypass the 36-clock no-lift test for the literal binary nearest-neighbor seed.

The matrix dictionary used here is exact: shifts are labeled cyclic permutation matrices, ordinary composition is matrix multiplication, and the signed real norm reads total coefficient mass. No such lower bound is asserted after changing bases, introducing denominators, rescaling the archimedean norm, or allowing cancellations that forget the marked integer shift-sum presentation. It is a finite archimedean cost test for proposed Frobenius comparisons, not global descent or a Gilbreath proof.
