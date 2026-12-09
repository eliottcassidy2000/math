# Prime-ending bridges: separating first-order current from short memory

December 9, 2026. An exact stationary formula and finite numerical diagnostic, following the seminar bridge decomposition. Color order is (1,3,7,9). Open and close each specified finite interval as a cyclic word on the primes it contains, and count 7→deleted run→3 with charge +1, reverse with charge −1. The bridge classes are only 1s, only 9s, and both.

For a stationary Markov chain with adjacent transition matrix P, π stationary, and H={1,9}, the rate of a nonempty bridge from a to b using only symbols in S⊂H is π_a P_(aS)(I−P_SS)^(-1)P_(Sb). This is the sum over all consecutive interior words terminating at b on exit. The mixed class is the H rate minus both singleton rates. For order k use states of k consecutive symbols, fit the transition to the next symbol from cyclic occurrences, and use precisely the same absorbing-chain equation on states whose last symbols are in S. The cyclic counts give a stationary distribution exactly. The total modeled bridge charge equals the empirical direct current by conservation on the remaining two-symbol chain, independently of how well the model fits the three-way split.

Observed through 2,000,000 (starting at the prime 7): (304,136,307). Fitted predictions:
- Order 1: (354.02,315.70,77.28).
- Order 2: (294.06,140.72,312.22).
- Order 3: (310.67,128.21,308.12).

The separate test interval (1,000,000,2,000,000] has observed charges (132,78,160). Fit to [7,1,000,000] and scale by counts from 78,495 to 70,435; the three-component absolute error is about 265 for order one and 85 for order two. This is finite-window evidence. The fitted model always reproduces joint observables involving at most k+1 consecutive symbols on the training set by construction, so in-sample agreement for sufficiently short runs alone does not demonstrate a predictive gain. The split keeps that caveat visible.


## Arbitrary alphabet: independent deletion counters and exact streaming

Fix two anchors and an alphabet of m other symbols, m at least one. Let B_T be the signed bridge total when the nonempty set T is the exact set of interior symbols, and J_S the direct anchor current after deleting the symbols in S (positive charge convention opposite to the newly created direct edge). Then J_empty−J_S = sum_(empty≠T⊆S) B_T. Boolean Möbius inversion recovers B_T from the named deletion currents. To realize a unit charge in any coordinate T, use a cycle with one direct edge between the anchors and its reverse bridge through an ordered listing of T. All unit-charge cycles can be concatenated at a common anchor without extra bridge chords. Thus the rank of the counters is exactly 2^m−1; no smaller linear list of readings recovers all signed charges. The exact left-to-right seam records startup or the last anchor and the current interior-symbol mask, for 1+2^(m+1) states. Distinct masks are separated by completing an opposite-anchor bridge, and startup or distinct last anchors are separated by supplying a nonempty interior symbol if necessary and then a suitable anchor. Running totals are additional data, not counted among these finite seam states.
