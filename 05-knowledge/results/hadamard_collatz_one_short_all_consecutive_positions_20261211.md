# The movable-short law runs at unit stride, even with the odd phase frozen

2026-12-11 · Hadamard. The [adjacent-test extremal index](slack_seminar_collatz_adjacent_insertion_extremal_index_20261211.md) used consecutive tests *inside one insertion-position class*, stride T. The restriction on insertion positions can be dropped entirely. For ordinary consecutive positions the extremal index is **1−A^(-2)=1−2^(-180)**. The number of controlled tests reaches `(1+o(1)) log R/(2 log A)`. It is not a claim about every insertion position up to r, where the requisite phase modulus can be much larger than R.

## Why the odd address does not need a new test

Retain the long-centered constants A,B,G,Z0,S and period T from the [one-short certificate](hadamard_collatz_one_short_beats_consecutive_longs_20261211.md). If a word has r longs and one short after j forward longs, put k=r−j. The ending centered coordinate is A^(2k)e_j with e_j the least positive CRT solution
```
e_j = A^(−2k) Z0                 (mod G),
e_j = −S B^(−2k−1)              (mod A^(2j+1)).
```
Define M_j=G A^(2j+1). When j increases by s, the binary residue is multiplied by B^(2s) modulo the smaller binary modulus. In the odd modulus the multiplier is A^(2s), but A²=B² mod G exactly. Consequently for **every** s≥1, without requiring T|s,
```
e_(j+s) = B^(2s)e_j  (mod M_j).
```
This uses the actual least coefficient at each j, not the special fixed e of the earlier existence proof.

We still condition r on one class modulo T, which fixes the consecutive-long coefficient m_r and therefore c_r=m_r/(GA). Within that class the phase runs through precisely one class modulo 2^h in each binary endpoint modulus, where h=30+v₂(T). This follows from v₂(S)=27 and v₂(B^(2T)−1)=3+v₂(T). The phase-to-coefficient map is a bijection onto the allowed mesh. Fixing e_j fixes the phase modulo 2^(90(2j+1)−h), and the next s positions expose exactly 180s more uniformly distributed binary bits.

Thus for X_j=e_j/M_j=c_r times the centered endpoint ratio, and a=A², b=B², the conditional law is exactly
```
X_(j+s)=(D+{b^s X_j})/a^s,   D uniform in {0,…,a^s−1}.
```
At the larger modulus this is simply the list of all independent top-digit lifts of the smaller residue; the changing odd target has already been absorbed via A²=B² in the odd ring.

## Observable laws

Discard the first floor(√log R) insertion positions so that the initial numerical mesh is finer than any fixed power of 1/log R. Stop at the largest j for which the terminal phase period `T·2^(90(2j+1)−h)` is at most `R/(log R)^2`. This leaves J=(1+o(1))log R/(2 log A) tests. In a fixed r-class, the law for r≤R differs from uniform terminal phase by O((log R)^−2); also discard the O(log R) counts too small to support all tested insertion positions.

The [adjacent-test block proof](slack_seminar_collatz_adjacent_insertion_extremal_index_20261211.md) now applies with a=A² and b=B². To see where the index comes from, below threshold z/J a hit continues exactly when the next top digit is zero, which has probability 1/a, and then its value contracts by b/a. Two nearby distinct cluster starts are excluded by the same exact s-step formula; beyond logarithmic separation its conditional interval error is ≤a^(-s). The resulting limit is
```
P(J·c_r·min_j ratio_j > z) → exp(−(1−A^(−2))z).
```
Equivalently the hit count has the compound Poisson law with cluster rate (1−A^(−2))z and geometric cluster size of stop probability 1−A^(−2), as in the stride-T argument but now without skipping positions. Since there are finitely many congruence classes, normalization by c_r also gives the same limit without conditioning on the class. Without that normalization the limit is a finite mixture, not generally one exponential. Passing back to ordinary ending integers changes a ratio by at most a term exponentially small in r and does not affect these limits on the retained sample.

## The physical odd-start version costs exactly one more bit

The preceding least-positive model follows the original unbounded-spacing search convention: it allows the earliest integer to be even. All later genuine readings are odd. To require a genuinely odd earliest seed, observe that x is odd exactly when its long-centered coordinate Z is even, since G,d,M are odd. After the backward word L^(r−j) S L^j, the earliest centered value is
```
B^(2j) (B^(2(r−j)+1)e_j+S) / A^(2j+1).
```
It is even iff the numerator is divisible by 2A^(2j+1). Thus just double the binary modulus, and use the odd consecutive baseline `2 A^(2r) m_r^odd`, where `m_r^odd` is the least positive residue of `(2A^(2r))^(-1)Z0 mod G`. An odd start and the literal integer return compositions force oddness throughout the physical strips. The denominator-doubling argument requires no extra search and changes neither the power (A^2) per refinement nor the law after normalization by (c_r^odd=m_r^odd/(GA)). In particular the extremal index remains (1-A^{-2}).

In the undoubled scan the bit saying whether the least positive coefficient already has odd ancestry is the *next* binary phase digit, not recoverable from the current coefficient alone. Under Haar phase in a frozen class this bit is fair conditional on all phase bits used through the current coefficient. The bits exposed at successive positions are independent, because successive coefficient moduli consume 180 additional phase digits. This independence is for the missing parity bits at their exposure, not independence of the endpoint values or of threshold hits. The one-short counterexample progression likewise lifts to odd ancestry by supplying one more 2-adic digit; the same fixed e works.
