# Exact divisor inventory for the two Armstrong twin orientations

The [orientation lock](https://github.com/eliottcassidy2000/math/blob/cba357ac191ef52df32b50efba249cb7fbdcdc6f/research/armstrong-double-twin-companion-orientation-lock.md) holds for a fixed packet. There is also a closed readout at a fixed seed k, before checking primes other than 3 and 5. Put C=2k²+1=3^v U with 3∤U, and let χ be the quadratic character mod 5. For 5∤C write
```
D=τ(U),      E=Σ_(u|U) χ(u)=∏_(p^a || U) (1+χ(p)+...+χ(p)^a).
```
Then the exact counts of companion digits d|C surviving the carry and the mod-3 and mod-5 tests, including both central twin members and both companion twin members, are:

* k≡±1 mod 5: (D+E)/2 upward candidates and no downward ones.
* k≡0 mod 5: no upward candidates and [v D + (v mod 2) E]/2 downward candidates.
* k≡±2 mod 5: neither. The central lower twin is divisible by 5 and exceeds 5 for k≥1.

Proof: in the first case the digit must be coprime to 3 and have χ(d)=+1, so count divisors of U with that sign. In the second it must be divisible by 3 and have χ(d)=−1. Writing d=3^j u, 1≤j≤v, its sign is (−1)^j χ(u). Summing (D−(−1)^j E)/2 over those j proves the expression. The product for E is exact by unique factorization. In particular E is either 0 or a positive integer: each nonsquare-prime factor contributes zero if its exponent is odd, one if even. In the Ferrers divisor box the downward correction is exactly the uncancelled final 3-slice when v is odd, not a new arbitrary residue bias.

These are exact raw candidate counts after the two small primes, not primality counts or even an all-prime admissibility test. For example k=1 gives C=3 and exactly one upward candidate d=1, producing (11,13,17,19). The formula also sees any long 3-rail: if k is divisible by 3 then v=0 and there are no downward candidates even in the downward mod-5 state.
