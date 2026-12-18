# Universal third-moment switching needs exactly 24 marks

The [sharp 14-mark second-moment library](https://github.com/eliottcassidy2000/math/blob/821295022002034bb132c66caa8340554adb5ded/research/prouhet-universal-14-mark-sharp-second-moment-switch.md) extends to a **sharp 24-mark library at order three**, not 28. This is for binary switches tried on separate supports, each preserving the digit count and the first three position moments. Universality means that the gcd of the integer jumps in every base b≥2 is exactly (b−1)^4.

Use the two jump polynomials
```
P(z) = (1−z)(1−z²)(1−z³)(1−z⁵)        [8 marks, 12 trimmed slots]
R(z) = (1−z)(1−z⁷)(1−z¹¹)(1−z¹³)      [16 marks, 33 trimmed slots].
```
The positive and negative positions of P are respectively (0,4,7,11) and (1,2,9,10). For R they are (0,8,12,14,18,20,24,32) and (1,7,11,13,19,21,25,31), respectively. In particular the coefficients of both switches really are in {0,±1}. The product of four factors gives exact agreement through the cubic moment. No assertion of optimality is made for the separate-slot total 45.

Every step of P is coprime to every step of R. Divide each factor by 1−b. If a prime q divides b−1 then the reduced factor is its step modulo q, and at least one of the two step lists entirely avoids q. If q does not divide b−1 and divides both normalized products, then b mod q has order >1 dividing a step in each list. This is impossible; q dividing b itself cannot divide either product. This proves the exact gcd at every radix, including even bases and primes dividing b−1.

## The parity budget in every order

For nonnegative x, Newton expansion at the parity indicator is the exact integer identity
```
1_(x odd) = Σ_(j=1)^x (−2)^(j−1) binom(x,j).
```
It follows by expanding (1−2)^x. Modulo 2^m terms j>m disappear. Two finite position sets with the same first m moments and counts have equal sums of each binomial polynomial of degree ≤m, hence their odd counts differ by a multiple of 2^m. This strengthens the square-sum mod-4 argument used at order two and is sharp for the difference of the odd counts in R at order three.

At least one switch in a universal order-m library must have unequal odd counts: otherwise every switch is divisible by z+1 in addition to (z−1)^(m+1), and their jumps share the extra prime 3 at radix 2. Thus that switch needs at least 2^m positions on each side. A second nonzero switch is also necessary for m≥1: a single switch whose normalized absolute value is 1 at every integer b≥2 has normalized polynomial constant ±1, and (z−1)^(m+1) has a forbidden coefficient of magnitude >1. Every nonzero binary order-m switch has at least m+1 sites on each side, since Newton's identities recover a multiset of at most m elements from that many power sums. Summing gives the lower bound 2^(m+1)+2(m+1). For m=3 this is 16+8 and the displayed templates attain it.

The same construction improves the higher-order upper bound to 24·2^(m−3) for m≥3: extend P by successive powers of two starting at 16, each exceeding its preceding span, and extend R by odd steps coprime to 30 and also exceeding its preceding span. The supports double at each step and the cross-step coprimality argument is unchanged. The upper and lower bounds need not agree for m>3.

There is an analogous, weaker distribution constraint for any prime q and any residue class modulo q. Let Δ be forward difference acting on q-periodic integer functions. Since (1+Δ)^q=1 there, Δ^q belongs to qΔ times an integral polynomial in Δ. Inducting shows Δ^(k(q−1)+1) is divisible by q^k on this module. Truncating Newton interpolation at order m therefore matches the two sets' counts in each residue class modulo q up to a multiple of q^floor(m/(q−1)). For q=2 it recovers the exact exponent above.

This fits the broader problem of preserving positional moments while retaining an arithmetically visible switch. It does not show that these supports fit a given histogram fiber, preserve its base-four/base-eight readouts, or produce a prime occurrence.
