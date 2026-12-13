# A203069: live label debt equals quadratic displacement energy

For any permutation a of the positive integers with displacement bounded by K, define the weighted label debt at cut n by
`F(n)=sum_(j≤n) a(j)−n(n+1)/2`.
This is nonnegative. Equivalently it is the sum of the labels already used above n minus the sum of the labels still missing below n. Just counting holes forgets their distance from the cut; the debt records that distance. The accumulated debt satisfies
```
Σ_(n≤N) F(n) = 1/2 Σ_(j≤N) (a(j)−j)^2 + O(K³)
```
with a uniform, purely boundary-sized remainder. If the frontier is completely clear at N, the error is exactly zero.

Indeed set δ_j=a(j)−j. The left side is Σ_(j≤N)(N+1−j)δ_j. Subtract twice that sum from Σ δ_j². What remains is the difference between the sums of (x−N−1)² over x in the first N used labels and over x=1,...,N. Their symmetric difference consists only of holes and overshoots at distance O(K) from N, at most O(K) of them. That proves the estimate and the exact statement at a reset.

Apply it to [A203069](https://oeis.org/A203069) using the bounded window and the verified [isolated prime and pair pulse table](https://github.com/eliottcassidy2000/math/blob/25ab5898eadad25fb7bcbff1a72bb366b360da4e/research/a203069_isolated_prime_pulses_and_seam_excess_bits.md). A singleton costs 4 units of accumulated debt. The gap-2, -4 and -6 pair pulses cost respectively 16,16,4 units, compared with 8 for two isolated events. Thus, if T_g(X) counts prime pairs p,p+g with p≤2X, the fixed-gap upper-bound sieve error in the linked pulse table gives
```
Σ_(n≤X) F(n)
   = 4π(2X) + 8 T_2(X) + 8 T_4(X) − 4 T_6(X)
     + O(X/log³ X).
```
No prime-pair asymptotic is needed. In this scalar cost the gap-2 and gap-4 pulses agree even though one moves two entries and the other moves five. The weighted measure records how far the queue was displaced, while the ordinary hole count cannot distinguish distance. The identity is also an exact way to compare finite clock surrogates on any interval between common resets.
