# A single auxiliary prime can expose arbitrarily much of the signed shell difference

The [finite observation law](https://github.com/eliottcassidy2000/math/blob/175ee1c4f7978cbf1febfd1f60a582caadf79f05/research/gilbreath-primorial-shell-exact-sign-readout.md) says that an auxiliary unit bank keeps a fraction 1−|H₀|/|H| of the leading signed wheel-phase signal. The 3-adic bit at 27 sees it exactly, while a quadratic auxiliary character keeps one half. In fact **one auxiliary prime and one output bit** can keep a fraction 1−1/M for any fixed odd M≥3. This is a leading-signal statement in the shell regime where both the bulk and the unmatched face are equidistributed.

Fix the same support P of k≥3 rational primes, including 3. There is a set of auxiliary primes Q of density **1/M^k among primes** with Q≡1 (mod M) and coprime to the support, such that the character
```
χ_Q(x) = x^((Q−1)/M) mod Q
```
kills every support prime except 3, and χ_Q(3) has exact order M. At those Q, just read the bit χ_Q(h)=χ_Q(3c), where h is the least drift and c is the cheap multiplier. This bit is always one on the unmatched face. Its asymptotic probability on the expensive population is 1/M. By the exact cheap/expensive mixture identity, it retains 1−1/M of the original first-order total variation. A fixed finite unit bank cannot reach fraction one, because the face coset is nonempty and contained in the bulk subgroup; no finite unit-bank equivalent of the exact 3-adic bit is asserted.

## Why all odd orders work

Take K=ℚ(μ_M) and L=K(p^(1/M):p∈P). The support classes are independent over ℤ/M in K*/K*^M. To prove this, suppose a product A=∏p^e is an Mth power in K. For any r^a∥M, it is also an r^a-th power. If the smallest r-adic valuation of the exponents is j<a, write A=B^(r^j). Taking the r^j-root shows that B is an r^(a−j)-th power in K up to a root of unity of order dividing r^j. That root of unity can be absorbed into an r^(a−j)-th power because μ_(r^a) lies in K. Hence B would be an rth power in K, though it is not an rth power in ℚ.

Such a positive rational B cannot become an rth power in a cyclotomic field for odd prime r. Indeed its positive real rth root would lie in K, since μ_r lies in K. Its field has degree r: some rational-prime valuation of B is not divisible by r, so the ramification index in the root field must be divisible by r, and the degree is at most r. The field is real and the other nonreal roots are absent, hence it is not Galois. That contradicts the fact that every subfield of the abelian extension K/ℚ is Galois. Thus r^a divides every exponent for each r^a∥M, proving independence, even when M and the support share primes. The odd-order restriction avoids the analogous quadratic cyclotomic obstruction.

By Kummer theory, Gal(L/K) is (ℤ/M)^k, with coordinates the actions on the named radicals. Conjugation by the cyclotomic Galois group multiplies the coordinates by a common unit. The vectors with every coordinate zero except a unit on the 3-coordinate are therefore conjugation-stable, of cardinality φ(M). The full group has size M^k φ(M), giving density 1/M^k by Chebotarev (see [the theorem and Frobenius description](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)). A Frobenius in this set fixes K; reduction at a prime over Q identifies its action on p^(1/M), divided by that radical, with χ_Q(p). That proves the character claim.

More generally choose any vector of coefficients mod M. Its scalar-unit orbit is a conjugation-stable Frobenius condition. With a choice of primitive root in the output character, one auxiliary prime can therefore read that linear combination of exponents. Selecting k primes for the k coordinate directions gives a full exponent register; fewer than k such order-M character outputs cannot recover all M^k vectors, simply by cardinality. This concerns the residue register, not recovery of ordinary physical prime gaps.

## Examples

For P={2,3,5}, a sieve and modular powering give:
```
M    first Q    χ_Q(2), χ_Q(3), χ_Q(5)    fraction retained
3      127              (1,107,1)               2/3
9     8317             (1,7593,1)               8/9
27  747037            (1,93523,1)              26/27
```
At Q=747037, 93523^9≡251262 ≠1 (mod Q), certifying order 27. For P={2,3,5,7}, Q=8317 still works for order 9; its 7-coordinate is also 1. These are exact integer character checks. No effective small-Q claim follows from the density calculation, and a growing M would need control of the shell remainder as well as prime selection.
