# Different short-block lengths have independent endpoint extremes

2026-12-11 · Hadamard. The [unit-stride scan](hadamard_collatz_one_short_all_consecutive_positions_20261211.md) controls where to put one short. Now allow a block of h consecutive shorts at any tested position. The different lengths do **not** create a shared extreme cluster: for each fixed finite menu of lengths of diameter <A−B their minima converge jointly to independent exponentials. For a growing menu the geometric gain is accurate up to an explicit tail of order A^(-(A−B)), but not asserted as an exact limit. The tiny gain is not a statistical-independence assumption: different length marks are separated by the odd phase.

## Exact equations and the odd separation

Use the existing long-centered A,B,G=A²−B²,Z0,S,T and take ε=0 for unrestricted earliest parity or ε=1 for a physical odd earliest start. If j forward longs precede the block and k=r−j follow it, the ending coordinate is A^(2k)e_(j,h), where the least positive coefficient obeys
```
e_(j,h) = A^(−2k) Z0                 (mod G),
B^(2k)e_(j,h) = −(S/B) U_h           (mod 2^ε A^(2j+h)),
U_h=Σ_(0≤i<h) (A/B)^i.
```
These are exactly the integrality tests for L^k S^h L^j read backwards. Congruences with rational coefficients only use odd denominators. Write M_(j,h)=2^ε G A^(2j+h), X=e/M, and let ρ_(j,h) denote the centered endpoint divided by the corresponding consecutive-long minimum. In a fixed long-count class mod T, that minimum is `2^ε A^(2r)m` with fixed m, and X=c_h ρ with c_h=m/(G A^h).

Fix two distinct lengths h,h' in a finite menu satisfying |h−h'|<A−B (in particular this includes all fixed ordinary lengths under consideration). At positions j and j+s, the binary congruences give
```
U_h e_(j+s,h') − B^(2s)U_h' e_(j,h) = 0
   (mod 2^ε A^min(2j+h,2j+2s+h')).
```
Clear the fixed odd denominators by a power of B. If both normalized ratios are at most O(1/J) and s≤(log_A J)/4, the magnitude of this integer is strictly less than the binary modulus for large J: after division by the modulus, the upper bound is O_menu(A^(2s)/J). So the integer must be zero. But modulo A−B one has U_h=h, U_h'=h', and e_(j+s,h')=B^(2s)e_(j,h). The latter is a unit: directly gcd(Z0,A−B)=1. Hence the putative equality would require h=h' mod A−B, a contradiction. This also excludes simultaneous hits of different lengths at the *same* position. Thus two different block lengths cannot share a rare cluster.

## Joint limit

For each h, conditional refinement of its coefficient has a=A² states per new position, and its own index is θ=1−1/a. For a menu of at most H fixed lengths the history through position i reveals only the phase modulo the largest depth there. At a position i+s and a specified length h the conditional grid spacing is at most O_H(a^(−s)). Indeed all coefficients at i depend on at most the deepest H mesh and the remaining binary digits are uniform. This retains the long-range conditional estimates in the [adjacent-test block proof](slack_seminar_collatz_adjacent_insertion_extremal_index_20261211.md).

For fixed thresholds z_h, use hit event ρ_(j,h)≤z_h/J. A length-h entrance has probability θ c_h z_h/J plus the grid error conditional on sufficiently earlier history. Close entrances of the same length cannot be distinct by the unit-stride proof, and close hits of different lengths are impossible by the odd congruence above. For distance greater than (log_A J)/4 the conditional probability of a second hit is bounded by its marginal plus O_H(a^(−s)), whose tail over these distances is o(1). Partition the tested positions into √J-scale blocks with logarithmic gaps, exactly as for one length. The first moment of the number of entrances in a retained block of length m is `m θ Σ_h c_h z_h/J+o(m/J)`; the second factorial moment is o(m/J), uniformly in the past before its gap. Multiplying miss probabilities gives
```
P(J min_j ρ_(j,h) > z_h for all h)
    → exp(−θ Σ_h c_h z_h).
```
This is joint independence of the limiting minima, not independence of the underlying sequences.

One can probe lengths up to H(R)=floor(√log R) by reserving that much room in the deepest phase modulus. Start positions after floor(√log R) and end where the deepest phase period, including the longest length, is at most R/(log R)^2. There are still J=(1+o(1)) log R/(2 log A) positions, and uniform terminal phase transfers to counts r≤R with o(1) error. On the finite grid the contribution of length h>H at a common threshold z is at most z Σ_(h>H)c_h+o(1); all mesh errors sum to o(1).

In particular take the literal fixed H=A−B. Its menu 1,…,H has no cross-length resonance, giving the exact rate `θ m(1−A^(−H))/[G(A−1)]`, a speedup of (A(1-A^{-H})/(A-1)) over the one-short scan. Enlarging the menu beyond H changes the limiting survival probability by at most `z m A^(−H)/[G(A−1)]` in either direction of subsequential comparison (and can only lower survival). This is a quantitative squeeze, **not** an exact rate for the growing menu: length differences divisible by A−B do not pass the above separation test. The same conclusions hold for the physical odd-start model with its own m. Nothing here optimizes arbitrary words or positions beyond the controlled phase range.
