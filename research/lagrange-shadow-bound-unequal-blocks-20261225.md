# Late unequal-slope block repairs are exponentially scarce

This extends [Euler's one-token shadow bank](https://github.com/eliottcassidy2000/each-problem/commit/6df775472cfa18b01a69cdd5f614da6aa18d7cd9) to varying block lengths. The setting is primitive quotient Haar word mass with independent token probabilities 2^(−h). A physical repair shares exactly the prescribed first j token positions and joins the same primitive terminal after respective nonempty blocks. Both block lengths are at most w. Require the reference to pass the slope screen at its terminal and the rival's relative inverse slope to be at most one, but not exactly one. This theorem allows an unequal number of odd steps, including rivals with longer duration if their inverse slope is smaller.

Write θ=log₂3, M=floor(θ(j+w)), and K=1+floor(log₃ M). The Haar mass of reference words admitting such a repair with a given reference length q≤w is at most

    (Σ_(r=1)^w binom(M,r)) (11/21)^max(0,j−K).

For the union across all reference lengths multiply by w. In particular for w=o(j) this upper bound is exp(o(j))·(11/21)^j, even when every positive saving and both depth directions are searched. It is an unconditional small-mass result about the reference cylinders, not a claim about their relative density in an arbitrarily selected subfamily.

## A shadow for unequal slopes

In shifted primitive coordinate z=3x+1 a block of length q, duration E and carry C has output (3^q z+C)/2^E. Let the rival block have length r, duration E' and carry C'. At their common endpoint, using z_j and y_j for the inputs to the two blocks,

    2^E 3^r y_j − 2^E' 3^q z_j = 2^E' C − 2^E C'.

Set A=2^E 3^r and B=2^E' 3^q, then define u_i=(A y_i−B z_i)/(A−B) over the common prefix. The hypothesis of unequal slopes makes A−B nonzero. The terminal u_j is determined *only* by the two block words. Each shared token h transports u by the usual affine map (3u+2^e(h))/2^h, since the weights of the affine combination add to one.

Cancel the common power 3^min(q,r) from A,B. If the depths differ, the remaining difference is a 3-adic unit and u_0 is already integral and 1 mod3. If the depths agree, the residual denominator has k=v₃(2^|E−E'|−1). A zero k is the same immediate case. For k>0, the numerator is divisible by 3 because the two physical starting z values are 1 mod3 and the coefficients are then congruent mod3. Thus v₃(u_0)≥1−k. Every application of the common affine step improves a negative valuation by at least one; once integral, the next step lies in 1+3 Z₃ since h and e(h) have the same parity. Therefore u_k∈1+3 Z₃. There is no requirement on the first k labels in the ensuing upper bound.

The two durations are ≤M: the native prefix screen gives E<θ(j+q), and relative inverse slope≤1 says E'−E≤θ(r−q), so E'<θ(j+r). For equal depths and unequal durations, k≤1+floor(log₃ M), by the elementary v₃(2^d−1) formula for even d (zero for odd d). Thus every possible pair of blocks requires a suffix of at least max(0,j−K) shared tokens to be an inverse word of a fixed terminal shadow in 1+3 Z₃.

## Counting the addresses

At a fixed 3-adic terminal in 1+3 Z₃, the legal inverse tokens are determined mod6 from the test 2^h u ≡ 3+2^e(h) mod9. Euler computes the three row masses 11/21, 8/21 and 2/21 by summing the geometric weights over the allowed classes. Independently, over h=1,…,6 the numerator sums with denominator 63 are 33, 24 and 6. Repeated inverse summation bounds the mass of any prescribed terminal's length-L inverse words by (11/21)^L. For each fixed pair of block words, the last max(0,j−K) reference-prefix tokens must be such an inverse word. Initial tokens may be summed with total mass one. The reference block's probability then multiplies this bound under the stated iid Haar law.

A positive r-composition with duration at most M has binom(M,r) possibilities. Sum over rival lengths and words; for each reference length the probabilities of all reference blocks sum to at most one. This proves the bound. If w=o(j), then M=(θ+o(1))j, K=O(log j), and log(wΣ binom(M,r))=o(j), giving the stated exponential comparison with the bare slope base 0.9465045768. This bounds late local repairs; it does not say all cumulative exclusions are small, nor does it apply to unequal-depth rivals without a long common prefix. Equal slopes are deliberately excluded: they need the additive carry divisibility proof instead.
