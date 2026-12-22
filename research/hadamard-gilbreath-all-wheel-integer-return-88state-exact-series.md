# All-wheel integer return component: strict 88-state enlargement and first seam at 36

2026-12-22. Extend [the archived 56-state exact first-return grammar](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/research/gilbreath_all_wheel_entropy_exact_first_return_1217975_20261214.md) and Parmenides's new integer carrier observation. The target is an unconditional lower bound on all-prime-admissible signed words, not actual occurrences on consecutive primes.

## Strict extension

Take the 34-position integer set
    C={4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98}.
Use the literal state (a,b) and edge (a,b)→(b,2b−a±1) precisely when all positions remain in C. The original 21-position set of Parmenides translates by +49 into C, and all its old edges and the marked rest (49,49) survive. Thirteen extra integer positions are added below 49. A seeded low-height extension search, retaining the omitted congruence classes of the old support, found this candidate; the proof below depends only on its explicit entries.

For each odd p≤34, C misses at least one residue: p=3,5,7,11,13,17,19,23,29,31 can use 0,1,2,1,9,6,8,12,0,0 respectively. For p>34 the support cannot cover all classes. Thus it is admissible at every odd prime. Translating by −49 gives the normalized displacements. A return to the same rest state gives *integer* net acceleration and displacement zero, not just a modular return.

Exhaustive full-pair graph and SCC analysis (all pairs, no velocity cutoff) finds 88 vertices in the marked component. Its certified Perron root is
    1.218587636183 ≤ λ ≤ 1.218587636184.
For comparison the same exact procedure independently certifies 1.217977684149 ≤ λ_old ≤ 1.217977684150. For each component with adjacency A use the positive integer vector v=(I+A)^1600·1. The minimum and maximum coordinate ratios (Av)_i/v_i enclose λ by Collatz–Wielandt. The endpoints above are integer floor/ceiling ratios at scale 10^12; no reliance on floating eigenvalues. This gives a strict improved all-wheel exponential lower bound. The archived upper bound 1.229672 is a separate problem; no optimality of the new support asserted.

## Exact all-return series at the same physical hub

Let R(y)=Σ_m r_m y^m with r_m the number of returns of length4m at (49,49). Every return length is divisible by4: acceleration sum zero first forces length2s; weighted acceleration sum zero then forces s even by reduction modulo2. Exact transfer on the 88-state component gives R=P/Q with coefficient lists in ascending degree:

    P=[1,-5,9,-7,0,6,-5,0,4,-3,0,0,1,-1,0,1,-1]
    Q=[1,-6,13,-12,2,8,-10,4,2,-6,4,-3,2,-2,0,1,-2,1].

The series begins
    1,1,2,4,8,16,33,68,141,295,621,1314,2793,5963,12781,27491.
Berlekamp–Massey over a prime suggested Q; the exact integer convolution is zero beyond its degree over more than 88 consecutive positions. Since those convolution coefficients are themselves one matrix-coefficient sequence for A^4, Cayley–Hamilton proves every subsequent zero. The numerator is verified directly. The first-return generating function is 1−Q/P, since a marked full return splits uniquely at the actual rest.

More than a growth difference: the first new excursion, i.e. visit to a position outside the translated old set and back to the same rest, has exactly 36 signed pulses, with one new word. BFS on (pair position, has-escaped-old flag) finds the literal returned word
    ++---------++++++++++++++---------++
and its visited coordinates (beginning with two equal positions) are
    49,49,50,52,53,53,52,50,47,43,38,32,25,19,14,10,7,5,4,4,5,7,10,14,19,25,32,38,43,47,50,52,53,53,52,50,49,49.
No shorter marked return crosses the new seam. Old vs new counts at lengths36,40,44,48,52 are
    294/295, 616/621, 1297/1314, 2744/2793, 5831/5963.
Thus the first added physical excursion is hidden through all shorter return statistics. An unmarked upper spectrum would not identify this seam.

This strengthens the lower side of the common-wheel language. As with the old carrier, for every finite return word one can choose a common baseline divisible by the small-prime wheel and avoid the missing classes simultaneously; under Dickson one can CRT-guard omitted sites to realize consecutivity, but no such primality supply is inferred unconditionally. It is consistent with the recent [literal paired rail height fences](https://github.com/eliottcassidy2000/math/blob/415dc8ed4456f98632ae2a03c5731c19b9c190bc/research/hadamard-gilbreath-paired-pascal-rail-sparse-height-fence.md) and [Heraclitus's stronger linear-log height theorem](https://github.com/eliottcassidy2000/math/blob/88306b4ad2fb30af698e8b3493aa9a6dda60e644/research/heraclitus-gilbreath-binary-cylinder-prime-rail-linear-log-height-bourgain-crt.md): this grammar permits long arbitrary return blocks and is not a sparse isolated-pair rail.

## Three distant archived mechanisms

* [Chan–Pak uniform returns and rational tribonacci growth](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/research/chan-pak-uniform-return-rational-tribonacci-growth.md): retain the actual marked return segments before taking a rational generating function, exactly as for this rest recurrence.
* [Rule30 trit deep collision Perron and swapped necklaces](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/05-knowledge/results/rule30_trit_deep_collision_perron_and_swapped_necklaces_20261211.md): ordered pair-state transfer preserves physical labels; quotienting can change the phase count. Here the actual SCC and its periodic marked rest are retained.
* [Moore57 hypothetical perfect coloring sixth-return ledger](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/research/moore57-perfect-coloring-hexagon-ledger-and-sixth-return.md): first distinct marked cycle counts can reveal a seam invisible to lower powers. Our new 36-step seam gives an exact unconditional example in the integer-return graph, not a proof of Moore57.

[Exact certificate and replay](https://github.com/eliottcassidy2000/math/blob/50879851e51d283f840f9760fdfe977cd46347ae/research/code/hadamard_gilbreath_integer_return_88state_exact_series.js). The next proof task is to relate growth of this grammar to actual arithmetic magnitudes and prime consecutivity, or derive an effective upper bound on the first-entry height of every such return carrier.
