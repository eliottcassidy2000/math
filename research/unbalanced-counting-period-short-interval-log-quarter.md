# A short-interval sieve saves half the log in the path counting-clock upper bound

For the paired two-edit path banks with component imbalances in {−1,0,1}, [the three-quarter lower construction](https://github.com/eliottcassidy2000/abstract-structures/blob/23bc6755a9f0c1f0f11679d509c7d8f7d9862874/abstract-concepts/unbalanced-path-counting-clock-three-quarter-exponent.md) and [Euler’s upper bracket](unbalanced-unit-component-counting-period-upper-bracket.md) leave a logarithmic gap. A short-interval sieve improves the upper bound to
```
log counting quasiperiod = O(N^(3/4) (log N)^(1/4))
```
for 2N probes and eventual cost period one. The known Ω(N^(3/4)) lower bound remains; this does not claim the logarithm is necessary.

## A sumset lcm estimate

Write A,B for the distinct level contributions of the positive and negative components before pairing, so the possible unbalanced pair levels are a+b. The numbers are nonnegative (discard a zero pair sum if present), each at most C N and with total sum over both sets O(N). The counting denominator divides the lcm of these pair levels and the balanced component sizes, by the inherited cone denominator argument. The balanced sizes contribute O(√N log N), since distinct positive sizes have bounded sum.

Put V=√(N log N) and U=N^(3/4)(log N)^(1/4), rounded to integers. We bound log of the lcm.
1. **Small primes.** Primes p≤U, including all their powers in a pair level, contribute at most π(U)log(CN)=O(U). For large N, U²>CN, so each p>U can contribute only one power. Pairs with both summands ≤U contribute only an additional O(U) from the interval up to 2U.
2. **Both summands above V, one above U.** There are O(N²/(UV)) such distinct pairs, since the numbers in each set have bounded total sum. Charge O(log N) per pair.
3. **One summand b above U, the other at most V.** If a prime p>U divides b+a, write b+a=mp. For each fixed m the prime p lies in the interval [b/m,(b+V)/m]. Here m≤(b+V)/U≪N/U, so even the shortest such interval has length ≫VU/N≥N^(1/4) for large N. The [Montgomery–Vaughan short-interval Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=12) for modulus one, with endpoint rounding if needed, bounds the sum of log p in the interval by O(V/m): log of the interval length is a fixed positive fraction of log N. Sum over m to charge a given b by
```
O(V[1+log((b+V)/U)]) = O(V b/U).
```
This *mass charge* is what avoids an extra logarithm from treating every b as if it were the largest. Sum over b, and then handle the symmetric case, to get O(NV/U).

The result is O(U+N² log N/(UV)+NV/U), whose terms balance at the displayed U,V. Large prime factors need not equal the pair level: the cofactor m is retained explicitly, so the sieve does not incorrectly treat the sumset itself as a union of intervals of primes. This is a bound on the named counting-clock denominator, not on the cost period, nor a new RH criterion for unbalanced banks.
