# Dyadic tapes determine the finite-memory boundary-spike exponent

Extend [Hardy's exact Pascal charge](https://github.com/eliottcassidy2000/math/blob/d3d68a35af1566ce2f42eb857d0e440905896986/research/hardy-gilbreath-boundary-spike-newton-charge.md), [Erdős's periodic witnesses](https://github.com/eliottcassidy2000/math/blob/41b5676fe93573ec3da659d5763350f5f487e09d/research/erdos-gilbreath-periodic-gate-sharp-boundary-cap.md), and [Euclid's memory-one maximum-cycle law](https://github.com/eliottcassidy2000/math/blob/0cf143066351e991362d470b1dc85f7eb815507e/research/euclid-gilbreath-markov-binary-lane-sharp-exponent.md). All claims concern the single boundary spike with a binary background and a certified lane, not consecutive-prime gaps.

Take any stationary binary Markov source of fixed memory m with strictly positive transition probabilities, and fixed height cap M≥2. Put K=M−2. Hardy's exact criterion says the admissible length-n tapes are
    g_t = ⊕_{j∈J} binom(t,j) mod 2,    0≤t<n,    J⊂{0,…,n−1}, |J|≤K.
This also follows by inverting the Pascal transform over F₂. There are at most Σ_{j≤K} binom(n,j) such tapes, so their total probability and their largest word probability have the same upper/lower exponential rates.

For W=2^r≥m, let E_W be the largest *mean log transition probability on the cyclic tape* among the words of length W with Pascal charge ≤K. For m=0 the mean uses the single-symbol probabilities. Set L=max |log p(b|history)|. The exact log survival rate E exists and satisfies
    E_W ≤ E ≤ E_W + m L/W,
    E = sup_r E_(2^r).
In particular the error is certified without requiring that a maximizing cycle of the unconstrained Markov graph fit the cap.

**Lower bound.** Any of the W-words can be repeated to an infinite admissible tape: for j<W the Pascal column t↦binom(t,j) mod 2 has period W by Lucas. A positive stationary initial law and subsequent periodic transitions give log probability per step tending to the cyclic mean. These give liminf ≥ E_W for every W.

**Upper bound.** Split any admissible word into aligned W-blocks and a terminal fragment. Write t=qW+i and j=bW+a. Lucas separates the high from low bits:
    binom(qW+i,bW+a) = binom(q,b) binom(i,a)  (mod 2).
Thus the q-th block is itself a W-word with at most K Pascal columns: the high bits only turn individual columns on or off, and equal low columns may cancel. This holds even if the original maximizing tape uses column indices that grow with n. The histories agree with the block's cyclic histories after its first m positions; replacing the first m terms costs at most mL in log probability. The initial context, incomplete final block and stationary prefactor change the fixed-W estimate by only O(WL+mL) in the total log. Dividing by n and using the polynomial enumeration gives limsup ≤ E_W+mL/W. Taking W→∞ proves existence and the formula. The cyclic means E_W are nondecreasing on dyadic W because period doubling repeats the same low columns with no extra charge.

The construction does not require a unique optimizing tape, attainment by any finite period, or independence among adjacent gates. The use of dyadic alignment is the same kind of low/high-bit separation as the [Rule 90 half-field archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-inverse-half-field-and-two-guard-rails.md), but here it bounds actual log probabilities of all finite admissible words.
