# Prime chord layers keep a native-label saving at every fault scale

**PROVED** for separately faulty reports. Let m tend to infinity through odd primes, put L=log m, U=L/log L, and let b=2t+s count wrong and erased report allowance. Offsets are 0≤j≤(m−3)/2, labeled gcd(m,j); a report is j² mod d_i and costs d_i. If b/U→α∈[0,∞), the sharp minimum cost is
```
( min_{k≥1} (k+α)^2/(2k) + o(1) ) L U.
```
If b/U→∞, with no upper restriction, it is (2+o(1))bL. This differs from the [smooth composite transition](https://github.com/eliottcassidy2000/math/blob/1b53b592af37eeff8634d558cadcea87ecd7082f/research/chord-composite-layer-linear-fault-sharp-transition.md): the corresponding formulas for a smooth layer require 2k instead of k, and 4 instead of 2 in the large-budget slope. This is gcd-label reading, not exact offset reconstruction, and does not apply to shared-group faults.

## Exact clean test on each survivor

The only distinct labels are those for j=0 and j>0. If M is the surviving lcm, every report on j agrees with zero iff H(M) divides j, where H(M)=∏_(q^a||M) q^ceil(a/2). Thus a bank is valid iff **every** deletion of at most b individual reports leaves H(M)>(m−3)/2. A collision when this fails is the literal pair 0,H(M). Squarefree survivor products contribute their full logarithm to H, not half; a fixed prime with a large power behaves differently.

## Optimizing the reports

For fixed positive α we may assume an O(LU) bank by the construction below. As in the [independent replication bound](https://github.com/eliottcassidy2000/math/blob/36799f9dbda41c3d0853af17dcf0f1b0921f931d/research/chord-layer-square-reader-linear-fault-sharp-replication.md), first spend o(U) deletions removing moduli exceeding L^(1+ε), with 0<ε<1/3 fixed. Primes at most L^(1−ε) contribute o(L) to log H; every remaining report has at most one larger prime, only to exponent one. The survival test requires h=(1−O(ε))U such named prime groups after any remaining allowed deletion. If r_q are their multiplicities, the sum of the d−h+1 smallest r_q (d groups) exceeds the remaining b′. By the order-statistic identity in the linked proof there is an integer k≥1 with
```
Σ_q min(k,r_q) > b′ + k(h−1).
```
For bounded α the witness k is bounded: prime groups q≤L/2 contribute at most (1/2+o(1))kU and all dearer groups contribute at most 2S/L=O(U), where S is total cost. Pick ε small enough that h/U stays above 1/2. Fill the cheapest prime slots with k slots per prime to price the right side. The prime number theorem gives a lower bound of (α+k(1−O(ε)))² LU/(2k)−o(LU). Let ε decrease to zero. At α=0 use the clean condition M≥H(M)> (m−3)/2 and the elementary prime-power price for Landau's bound: the prime powers in M cost at most S in total, so log M≤(1+o(1))sqrt(S log S). This gives S≥(1/2−o(1))LU, as required.

For the finite-α upper bound take k separately faultable copies of each prime through (1+α/k+o(1))L with positive slack: deleting b reads can remove at most floor(b/k) complete prime groups. The prime number theorem makes the retained squarefree product exceed the window. Its cost is the stated expression. Replication first improves the leading constant at α>√2; the k-to-(k+1) transition is exactly α=√(k(k+1)).

In the supercritical case an upper bound uses k=ceil(b/U) copies and primes through (2+ε)L. Surviving product logs exceed L, and the cost is (2+O(ε)+o(1))bL. In the lower bound discard moduli >L^(1+ε) at o(b) fault cost, preserving h=(1−O(ε))U and the same multiplicity dual. Now k need not be bounded. With n=floor(b′/k+h−1) the price of these slots is at least (1−o(1))kn² log(h−1)/2, uniformly because n≥h−1→∞. AM–GM gives at least (1−o(1)) 2 b′(h−2)log(h−1). This is (2−O(ε)−o(1))bL. The argument never assumes an upper bound on b. The *large-prime layer itself* is where the smooth arithmetic hypothesis matters; a smaller erasure budget is not needed to retain the saving.
