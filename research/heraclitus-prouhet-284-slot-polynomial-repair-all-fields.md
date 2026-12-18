# The compact sextic dilation repair is universal over rings, not just integer radices

The 284-slot Gloden pair [fails at exactly two integer radix classes](https://github.com/eliottcassidy2000/math/blob/4b0aafec3d7eb0cbf4a99002799da606e0a5e31c/research/prouhet-284-slot-sextic-library-exact-radix-exception.md), and [adding its doubled small stencil repairs them](https://github.com/eliottcassidy2000/math/blob/f72db784f0ac9333d21fa7e843210c3f752f456e/research/prouhet-284-slot-sextic-library-minimal-bad-class-repair.md). The same layout also repairs **every extension-field obstruction at once**: the three normalized jumps generate the unit ideal in Z[z]. This is the analogue of the [step-product Bézout decoder](https://github.com/eliottcassidy2000/math/blob/591ebeee8c7af331e4737723b0300a436ab4293d/research/prouhet-universal-erasure-bezout-before-radix-specialization.md) for this noncyclotomic small stencil. It needs no extra slots or marks beyond the published 156-mark, 284-slot repair.

Write Q=P/(1−z)^7 for the normalized 14-mark Gloden switch and R=∏ Φ_l(z) for the normalized parity partner, with l in {23,29,31,43,47,109}. For the original pair, the entire obstruction ring is
```
Z[z]/(Q,R) ≅ F_59 × F_59 × F_(61²) × F_(563²) × F_(185509061²).
```
The factors have named cyclotomic orders 29,29,31,47,109 respectively. Only the first two can be read at integer radices. No obstruction is supported at orders 23 or 43.

## Recovering the ring

Use the exact norms in the cited replay: 1,59²,61²,1,563²,185509061². Since R is monic, the finite abelian quotient is the cokernel of multiplication by Q on Z[z]/R, whose order is the resultant, the product of these norms. At each listed characteristic p the cyclotomic orders are distinct and p does not divide any of them; their mod-p roots have distinct specified orders and are simple. Only the indicated order has nonunit resultant. At 59 the known gcd with Φ_29 has degree 2 and two distinct linear roots. At 61,563,185509061, p≡−1 mod l implies each root of order l lies in a degree-two orbit. The mod-p gcd is nonzero by the norm and its degree cannot exceed 2 because a nullity of r already consumes r powers of p in the determinant. Thus it is one quadratic orbit in each case, necessarily the inverse pair {α,α⁻¹}. Since the nullity consumes the full norm exponent at each prime, the p-primary quotient is killed by p; no higher adic extension is hidden in this ring. Its products over the four distinct characteristics give the displayed ring.

## Exact classification of one-dilation repairs

The divided jump of P(z^m) is S_m(z)=Q(z^m)[m]_z^7, where [m]_z is the geometric sum. At a named root α of prime order l, if m=0 mod l, then [m]_α=0. Otherwise that factor is a unit. In the latter case α^m remains of order l, where Q's only zeros in this characteristic are α and α⁻¹. Thus in the indicated field factor,
```
S_m vanishes  ⇔  m ≡ 0, 1, or −1  (mod l).
```
For the two 59 factors the condition is the same. Consequently the augmented library admits an integer-polynomial Bézout decoder iff m avoids those three residue classes separately modulo 29,31,47,109. In particular m=2 works in every characteristic and all residue degrees, not only on the two integer-visible branches. When m fails, the exact remaining obstruction ring is the product of the factors at orders it fails. One can also cut out the repair directly: a polynomial whose class is invertible in Z[z]/(Q,R) has an inverse there, so a lift of that inverse gives 1 as a polynomial combination of Q,R,S_m. Evaluating that identity works in any commutative ring.

A concrete separation between integer and polynomial universality is m=31: it is 2 mod 29, so it repairs both integer-visible branches, but it is 0 mod 31 and leaves the F_(61²) obstruction. In the *same* 284 slots the positive dilation choices fitting the old stencil have m≤2, since its trimmed degree is 102. Thus the published m=2 is the only nontrivial dilation that fits the old width; it repairs both kinds of obstruction.

This is a statement about the exact algebra of stencil reads, not about prime indicator weights or transport between arithmetic primes.
