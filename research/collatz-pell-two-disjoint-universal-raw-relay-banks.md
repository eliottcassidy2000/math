# A disjoint backup for the universal raw Pell relay

The [symmetric cyclotomic raw relay](https://github.com/eliottcassidy2000/math/blob/a11301594df2520659abc7874c2d43d866a28fa5/research/collatz-pell-universal-two-prime-power-unshifted-relay.md) uses primes where U=5+2√6 has order q. A second integer supplies a **disjoint** bank where U has order 2q. Each bank contains at most two prime-power reads that jointly recover the digit, at fixed branch. Hence at most four unshifted raw seed reads tolerate one flagged erasure, without asking for an oriented Pell coordinate.

Take odd prime q≥37643, m=(q−1)/2, and U^j=A_j+D_j√6. The two integers are
```
 S_+ = A_m+3D_m,   (U−1)U^m S_+ = U^q−1;
 S_- = A_m+2D_m,   (U+1)U^m S_- = U^q+1.
```
Both identities follow by expanding U^(m+1)∓U^(−m). The second is equivalently the signed reciprocal cyclotomic sum. Its prime factors are good: 2 cannot divide the odd S_-; at the ramified prime 3 reduce U to −1 and evaluate Φ_(2q)(−1)=q, a unit. For any other prime U+1 is invertible because its norm is 12. In characteristic q the cyclotomic polynomial reduces to (U+1)^(q−1), so q is excluded as well. At any divisor l, U^q=−1 and U≠−1, hence the order is exactly 2q. The two banks have disjoint primes, since their orders differ. Neither contains 5 or the fixed denominator P=14755320499: their unit orders are 4 and P−1=2·3·1523·1614721. Both banks are nonempty.

Keep the exponent parity known, as supplied by the rung's signed branch. At any full prime power l^a∥S_-, the unit still has order 2q and the q possible exponent phases lie in one parity class. Thus a common sign cannot identify different phases. A raw square collision must be a signed conjugation, as for the plus bank; at most one of its two signs can preserve the parity coset, because multiplying by −1 adds q to the exponent. As before, a genuine collision has two unit coordinates and the sign test lifts to the entire prime power.

If all reads in the minus bank fold at the same center c mod q, take −m≤c≤m. Either sign and either representative of c mod 2q forces l^a to divide the imaginary coefficient of (7+2√6)U^c. Consequently S_- divides that coefficient. But:

* For |c|<m its absolute value is at most 2A_(m−1)+7D_(m−1), less than S_-=9A_(m−1)+22D_(m−1). It is nonzero because otherwise U^c=±(7−2√6)/5, not integral.
* At c=m the coefficient is 2A_m+7D_m, strictly between 2S_- and 3S_- since 0<D_m<A_m.
* At c=−m its absolute value is 7D_m−2A_m, positive and smaller than S_- since √6<A_m/D_m≤5/2.

Therefore one minus-bank read is injective or two have different reflection centers. The plus-bank proof supplies an independent set of the same size bound. After any single reported erasure, at least one whole set remains. The same two sets also detect a single wrong report by decoding each bank and checking for disagreement or an invalid bank. They need not correct a lie with only these two banks.

For q=7 the raw integers are S_+=1079=13·83 and S_-=881. The latter is prime, so the contradiction alone shows it is unfolded. The result is only a finite relay/erasure certificate on the fixed genuine Collatz witness family, not a global arithmetic descent or an assertion about replacing the prime powers by their radicals.
