# Significant-bit decoding at many cutoffs

[Shannon's single-cutoff significant-bit decoder](https://github.com/eliottcassidy2000/math/commit/c9f3a218b64aea4bcd1f7338147f3b74b3ec7486) keeps almost all the total variation of two Mersenne-padded clock laws, without marked probes. The *same one mantissa reading* can be decoded at many different cutoffs. Their majority vote gives a substantially sharper loss guarantee.

Let Δ be the total variation between the two original divisor laws on fixed finite odd supports. Independently pad either law by distinct fresh prime degrees, with each clock p active with probability 1/p, and use the same padding law on both sides. Observe only the first b fractional mantissa bits of the padded denominator, not its binary exponent. For **every fixed c<1/2**, uniformly over the upper padding limit and over deletion of padding primes,

    TV(observed laws) ≥ Δ · [1−2 exp(−c log b·log log b)]

for all sufficiently large b (depending on c and the old supports). Logarithms in the error bound are natural. In particular this proves loss smaller than every fixed inverse power of b. This is a decoder guarantee, not an optimal lower bound on the true loss.

## One observation supports many decoders

For any cutoff y≤b, let S_y=Σ_{p≤y} p I_p be the sum over the active padding degrees at or below y. The log₂ phase of the full padded denominator equals the phase of its odd prefix integer D_y plus a drift of absolute value O(2^(-y)); the integer contributions from larger p disappear. This drift bound is deterministic.

Fix K sufficiently large in terms of the largest old divisor, say K=6+ceil(log₂ D_max). On S_y≤y−K the possible prefix integers are at most D_max·2^(y−K). Different old divisors and different prefix subsets give distinct odd integers, by coprimality. Their circular log phases differ by at least the reciprocal of twice this size times 1/log 2: scale one of the integers by a power of two to align the phases, and use that two distinct aligned integers differ by at least one. This separation exceeds twice the tail drift plus the diameter of an observed b-bit mantissa bin. Consequently the same observed bin determines the old divisor at **each** such good cutoff. A decoder for y enumerates the good prefix values and tests the observed bin against their drift intervals; it may abstain if no prefix matches. It needs no information about which clocks fired.

## A majority of bad scales needs many active bits

Take a fixed R>1 and cutoffs y_i=R^i, up to N=floor(log b/log R). Use only i₀≤i≤N, where i₀=ceil(δN) with fixed 0<δ<1. Vote among the local decoders, treating abstentions as misses. If a strict majority of the cutoffs are good, the old label is decoded. Let F be the event that at least half the cutoffs are bad. On F,

    Σ_(i=i₀)^N S_(y_i)/y_i ≥ (1/2−o(1))(1−δ)N,

since a bad scale has S_(y_i)/y_i>1−K/y_i. This is a sum of normalized bit costs, not a count of independent bad-cutoff events.

For each prime p≤y_N, take j(p) to be the first index in the used range with p≤y_j(p), and put Z=Σ_p (p/y_j(p)) I_p. Its summands are independent and bounded by one. The geometric tail of a prime's contribution gives the deterministic inequality

    Σ_(i=i₀)^N S_(y_i)/y_i ≤ Z/(1−1/R).

Its expectation is bounded independently of b. The first block contributes at most π(y_i₀)/y_i₀, and each later block at most π(y_j)/y_j=O_R(1/j), by Chebyshev's elementary prime bound. The sum starts at a positive fraction of N.

For a sum of independent [0,1] variables of mean μ=O_(R,δ)(1), the exponential-moment inequality gives Pr(Z≥z)≤(eμ/z)^z for z≥μ. Hence

    Pr(F) ≤ exp(−[ (1−δ)(1−1/R)/(2 log R) − o(1)] log b·log log b).

Choose δ small and R close to one to make the coefficient exceed any prescribed c<1/2. Bad scales need not be independent; the exponential bound applies to the underlying clock activations. Deleting primes and truncating the upper padding range only decreases the probability bound.

The event F depends only on padding, and hence has the same probability under each old law. Conditional on its complement, the majority decoder recovers the original label, so that the conditional observed TV is exactly Δ. On F it is at most Δ by data processing. The reverse triangle inequality for the two conditional signed measures yields the claimed factor 1−2 Pr(F).

## Finite replay

This checks all active subsets of ten fresh binary clocks and every old divisor in the 105/5607 supports. Each test uses one exact mantissa bin, finds candidates at five cutoffs by rational interval comparisons, and verifies every certified vote and every strict good majority. The small-b weighted bounds printed by the replay are checks, not an assertion that this particular short list of cutoffs improves the single-cutoff bound at those sizes.

```js
undefined
```
