# Extra calibrated reads: exact noise constant and optimal layouts

Extend [Hadamard's minimum-read constant](./tournament-clock-calibrated-anchors-sharp-physical-noise-constant.md) to N readings with t arbitrary lies, e visible erasures, and k=N−2t−e≥2. A known anchor reports F(d)=cosh(a)−cosh(a−d), to absolute accuracy ε on a circle of circumference 2a. For a fixed distinct-anchor bank define:
- L_k: the shortest closed arc containing k anchors;
- D_l: the minimum over anchors u of the l-th smallest distance from u's antipode to **other** anchors, for l=k−1.

Then the exact leading minimax error is
```
ε / sinh(g_k) + o(ε),   g_k=min(L_k/2,D_(k−1)).
```
As at minimum budget, if k=2 and an antipodal anchor pair occurs, exact identifiability fails; otherwise g_k>0. For k≥3, antipodal anchors are allowed.

**Proof.** Two positions fit a common transcript iff some k anchors have F discrepancy at most 2ε. Necessity drops the erased positions and both lie sets. For sufficiency use midpoint reports on those k, and distribute the remaining 2t+e positions into erasures and the two disjoint lie sets, reporting the opposite candidate's exact value at each nonerased position in a lie set. At zero noise two distinct candidate positions have equal distances only at their two antipodal bisectors. Thus with k≥3, or k=2 without an antipodal anchor pair, compactness forces all ambiguous positions into short arcs as ε→0.

For a pair of nearby positions at separation s, take a subsequential limit of its midpoint x. If x is not an anchor, the limiting discrepancy divided by s at anchor u is sinh(dist(antipode(x),u)), including the zero slope at its own antipode. The maximum over any k anchors has slope at least sinh(L_k/2), exactly attained by centering the antipode of x at the midpoint of a shortest k-arc. If x is an anchor, comparison there may have zero discrepancy by exact reflection. For the other anchors the ordinary slope formula holds, so the smallest possible maximum is sinh of the (k−1)-st closest distance to its antipode. Choosing an exactly reflected pair at that anchor attains it. If a minimizing smooth midpoint is itself an anchor, that one slope only gets smaller at exact centering; the two-case lower bound still applies. These compactness and attainment arguments give largest ambiguous distance 2ε/sinh(g_k)+o(ε). The midpoint of the shortest arc enclosing a feasible set attains half its diameter, and an ambiguous pair forces that half-diameter as lower bound.

## Optimal layouts for several regimes

Write l=k−1. Every layout has g_k≤a l/N by averaging the arc sums of l consecutive gaps. **If N and k have opposite parity**, the regular N-gon attains that bound: its l-th other anchor from any antipode is at distance l a/N. This handles arbitrary surplus reads of that parity, not just k=2.

**If N and k have the same parity and (N+1)/l is an odd integer**, the exact best value is a l/(N+1). The regular (N+1)-gon with one vertex deleted attains it: its short k-arc has length at least 2al/(N+1), and deleting a site can only improve the antipodal rank bound at all remaining anchors. For the upper bound put r=(N+1−l)/2; by hypothesis r is a multiple of l. If g were larger, all spans of r consecutive gaps would be at least 2gr/l>a−g. The complementary bound then puts each of the l marked positions indexed r through N−r clockwise from any anchor within distance strictly less than g of its antipode. This violates D_l≥g. Examples include Hadamard's even-N minimum-budget result and N=5,k=3.

**With no faults, k=N**, the exact optimal value at every N≥2 is
```
a − 2a/(N+floor(N/2)).
```
Indeed L_N=2a−G, where G is the largest consecutive gap. For any anchor its most distant other anchor from its antipode is its physically closest neighbor viewed from that antipode, so D_(N−1)=a−max_i min(gap_i,gap_(i−1)). Put c=a−g. Every gap must be ≤2c and no two consecutive gaps may exceed c. At most floor(N/2) gaps can exceed c; total circumference is therefore ≤(N+floor(N/2))c. Equality is attained by giving a maximum independent set of gaps length 2c and all other gaps length c. Thus using extra reliable reads can change the optimal layout to **alternating doubled gaps**, rather than a regular polygon with one vertex omitted. For N=4 the exact g is 2a/3, larger than 3a/5 in the omitted-vertex layout.

No optimum is claimed for the remaining same-parity pairs N,k. This is a calibrated-circle theorem, not a bound for uncalibrated references or the recovery of a prime row.

## Archive connections

- [Five adaptive versus six fixed Pell reads](./collatz-pell-37643-branch-digit-five-adaptive-one-lie.md) similarly prices exactly which reads survive a fault rather than replacing a named surviving condition by a total count.
- [Circular co-offset gap replay](../04-computation/lrc14_mumin_proof_macmini_0618s2.py) marks actual consecutive gap sums; here those sums determine L_k and the extremal layout in two parity regimes.
- [Two-span Gilbreath guard clock](./gilbreath-two-span-guard-cycle-optimal-chords.md) shows why one must test separate obstruction classes on a physical circle. Here smooth midpoints and cusp reflections are the two obstruction classes, and optimizing only one can pick the wrong bank.
