# The pinned rational packet has a fourth-power height cutoff

Improve [Hadamard's sixth-power bound](https://github.com/eliottcassidy2000/math/blob/47162d9d0c1f519fcdbd63eab617869a0e61df60/research/hadamard-pollock-packet-denominator-sixth-power.md), using the same individual reduction and denominator-compression lemma. For the fixed-root singleton m and total 5m the cutoff is **O(H⁴)** when coefficients in each rational index formula are bounded by H. This is a bound on a formula bank, not on actual representations.

Beyond the individual polynomial-part cutoff (already smaller than order H⁴), write the quartet as ℓ_i(X)=α_i X+β_i=(c_i X+b_i)/a_i, with 1≤a_i≤H, |c_i|≤H, |b_i|≤3H. At the candidate root all four values are positive integers. Beyond 3H no slope can be negative. Sort the a_i in increasing order, and put P=∏a_i.

If Σℓ_i=4X fails as an identity, clearing its denominator gives an integral linear polynomial with constant at most 12H⁴ in magnitude. A positive integer root divides that constant. Otherwise Σα_i=4, Σβ_i=0, and 0≤α_i≤4. Hadamard's denominator-compression lemma applies: the integral marked values at m and the integer slope sum ensure that
```
 C(X)=P[Σℓ_i(X)³−5X³−X]
```
has integer coefficients. It is nonzero by the [five-adic pinned affine obstruction](https://github.com/eliottcassidy2000/math/blob/aed63613885b111f7f3f5e61c6a727fbdaa311b8/research/hadamard-pollock-pinned-affine-five-adic-obstruction.md). The candidate m divides the **first nonzero coefficient** in increasing degree. There is no need to bound every coefficient uniformly before learning which one is first.

## The constant coefficient already has the needed bound

The four-intercept sum-of-cubes formula is
```
 Σβ_i³ = −3(β₁+β₂)(β₁+β₃)(β₂+β₃).
```
Here |β₁+β₂|=|β₃+β₄|≤6H/a₃, |β₁+β₃|=|β₂+β₄|≤6H/a₂, and |β₂+β₃|≤6H/a₂. Therefore
```
 |C(0)| ≤ 648 H³·P/(a₂² a₃)
         = 648 H³·a₁a₄/a₂ ≤ 648 H⁴.
```
This uses the largest denominators in the **same named** complementary pairs, rather than replacing three unrelated factors by their worst coefficient box.

## If the constant vanishes, keep its exact factorization

If C(0)=0, the intercepts consist of two opposite pairs. Consequently max_i |β_i|≤3H/a₂: a nonzero maximum occurs twice, and one of those two denominators is at least a₂. Now the linear coefficient satisfies
```
 |[X]C| = P |3Σα_i β_i²−1| ≤ 108 H² P/a₂² + P ≤ 109 H⁴.
```
The quadratic coefficient similarly satisfies |[X²]C|≤144H·P/a₂≤144H⁴ using Σα_i²≤16. Finally |[X³]C|≤(64+5)P≤69H⁴. Whichever coefficient is first nonzero gives the claimed cutoff (the numerical constant is 648 once above the individual cutoff). This is valid even with a constant index or repeated slopes.

The same factorization is the one used to collapse an [actual opposite pair at a prime root](https://github.com/eliottcassidy2000/math/blob/48589d92f9b7cb607848556f7c45b26925d12dc5/research/hadamard-pollock-centered-prime-cube-symmetry-rigidity.md), but here its role is to save two powers of coefficient height. It also uses the [observation atlas's single-frame condition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): use the marked integral point to clear the cube sum, then return to the original frame to bound its lowest live coefficient. The [quadratic integer parameter construction](https://github.com/eliottcassidy2000/math/blob/d7ae415e867e295fdcaf431fa892805b917bcbd0/research/pollock-pinned-quadratic-parameter-family.md) is not a rational section in m and is unaffected.
