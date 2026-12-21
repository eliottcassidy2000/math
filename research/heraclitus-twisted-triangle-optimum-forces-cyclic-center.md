# Large optimal twisted-triangle carriers must use a cyclic center

The [unrestricted center minimum](https://github.com/eliottcassidy2000/math/blob/d90f96ab01e48af4224a6695025a71ed7ad64769/research/heraclitus-twisted-triangle-mixed-clock-exact-unrestricted-center.md) and [shared-square comparison](https://github.com/eliottcassidy2000/math/blob/c5eecfeef74a53e42dc42a8179bfcb158b7c385e/research/weil-twisted-triangles-exact-center-price-variable-squares.md) allow a stronger rigidity test. Let s=v₂(m). If s≥13, **every minimum carrier has cyclic center C_(2^(s+3))**, and in every triangle some marked square has order 2^(s+2). Thus in this regime one cannot retain the optimal group order with a distributed nonelementary register of smaller exponent. The cutoff is sufficient, not asserted sharp.

## A near-cyclic automorphism bound

For an abelian 2-group A of order 2^k, write A=C_(2^e)⊕H with e its largest cyclic exponent, and q=k−e. Suppose k≥16 and A admits an automorphism of order 2^(k−2). On A/2A of dimension r, such an automorphism has order dividing 2^ceil(log₂ r); the kernel of reduction has exponent at most 2^(e−1) by repeated squaring. Since r≤q+1, we obtain q≤1+ceil(log₂(q+1)), hence q≤4. If q=0 we are done. Otherwise let 2^f be the exponent of H, so 1≤f≤q.

Two characteristic subquotients see opposite off-diagonal entries:
```
A[2^f] = 2^(e−f) C_(2^e) ⊕ H,
A / 2^f A = C_(2^f) ⊕ H.
```
Both have order 2^(q+f), at most 2^(2q). By the [abelian automorphism bound](https://github.com/eliottcassidy2000/math/blob/d90f96ab01e48af4224a6695025a71ed7ad64769/research/heraclitus-twisted-triangle-mixed-clock-exact-unrestricted-center.md) their 2-power automorphisms have order at most 2^max(1,2q−2), using the small-order cases for q+f≤3. Set n=2^(e−f−2); here e≥12 and f≤q≤4, so e−f−2≥max(1,2q−2). Thus T^n acts trivially on both subquotients. Being trivial on A[2^f] fixes H pointwise and kills the H-to-long entry; being trivial on A/2^f A kills the long-to-H entry. Hence T^n acts by a pure scaling λ on the long cyclic summand.

Already for T, the short-to-long entry lies in 2^(e−f)C_(2^e), so the induced action on the long quotient of order 2^(e−f) is multiplication by an odd unit u. Therefore λ≡u^n≡1 mod 2^(e−f), since odd-unit orders there divide 2^(e−f−2). Squaring at most f more times kills λ. This bounds the order of T by 2^(e−2), strictly below 2^(k−2) for q>0, contradiction. This establishes that the large maximum can only be realized by a cyclic group.

## Apply to the center and its marked squares

At the unrestricted minimum the center has order 2^(s+3), so has no odd part, and the marked return forces its automorphism to have 2-power order at least 2^(s+1) after discarding the odd part. The general bound makes this the maximum. For s≥13 the preceding lemma applies, forcing cyclicity.

Write the action on the center as multiplication by an odd unit u. The triangle product w changes by z on return after m steps. As m is divisible by 2^s, the odd-unit power u^m is 1 modulo 2^(s+2); hence w cannot lie in twice the cyclic center, or the change would vanish. Thus w generates the center. Now w² is the product of the three marked squares times z. On a cyclic 2-group the order of a product is no larger than the largest order of its factors, and w² has order 2^(s+2). Therefore one of the three squares must have at least that order; all squares have at most that order. Equivalently every triangle needs a marked generator attaining order 2^(s+3).

The two opposite subquotients are essential: one kills the entry running into the large cyclic factor, the other kills the entry leaving it. The result is a structural restriction on size-minimizing local rotating carriers, not a new ordinary automorphism-tower rung.
