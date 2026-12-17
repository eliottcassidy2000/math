# One central mark gives unconditional eta-square decoding near logarithmic depth

Combine the [central-prime anchor](https://github.com/eliottcassidy2000/math/blob/35763f5a979353a265966409508c7f2cf2f7b942/research/gilbreath-eta-central-prime-binomial-window.md) with the [density-one endpoint argument](https://github.com/eliottcassidy2000/math/blob/819cdf8d6e1ec53454135a5e4b206bcb15f26fd2/research/heraclitus-gilbreath-eta-decoder-density-one-depth.md). A single middle prime, with no maximum-gap hypothesis, decodes **every positive-depth cell** in the cone for all but O(1/B) of prime starts in [X,2X] at depth

    t = floor(ℓ − (5/2) log₂ ℓ − 2 log₂ B − C),   ℓ=log₂ X,

for absolute C sufficiently large and B≥1, whenever t≥1 and X is sufficiently large. The two-endpoint density guarantee subtracted (7/2) log₂ ℓ. The new estimate needs no additional marks and does not assert the prime-2 wall.

## Exact deterministic bound

Let p₀<⋯<p_t be positive odd integers, m=floor(t/2), S=2p_m, Q(x)=(x²−1)/24, and g_i=p_(i+1)−p_i. Put w_i=binom(t−1,i) and let W_- and W_+ be the sums of sqrt(w_i)g_i over i<m and i≥m, respectively. Then for **each cell** at each positive depth j≤t, with this same S,

    |24 D^j Q − S D^j p| ≤ W_-² + W_+².

The first-row error is g_i(p_i+p_(i+1)−2p_m). Its absolute value is g_i² plus 2g_i times the sum of the gaps strictly closer to the middle mark on that side. The weights w_i are nondecreasing as one approaches the mark on either side, so w_i≤sqrt(w_i w_k) whenever k is such a closer gap. Hence the apex Pascal-weighted sum of absolute first-row errors is at most W_-²+W_+², just by expanding both squares. For an interior cell at depth j starting at i, any local weight binom(j−1,k) is at most the global weight binom(t−1,i+k): in the product of (1+x)^(j−1) and (1+x)^(t−j), retain the degree-i term of the second factor, whose coefficient is at least one (0≤i≤t−j). The two-input absolute-difference error bound therefore gives the same global majorant without any union over depths or sites. If the bound is strictly below S, nearest-even rounding of the scaled eta cells recovers every original positive-depth cell. For common residue mod d one may round to dZ and replace S by dS/2 in that criterion.

## Unconditional average over prime starts

The square-root Pascal bank has mass O(2^((t−1)/2) t^(1/4)). An elementary bound uses Cauchy–Schwarz with A_i=1+(i−(t−1)/2)²/t: Σw_i A_i≤(5/4)2^(t−1) by the binomial variance, and Σ A_i^−1≪√t by comparing the two monotone tails with the integral of 1/(1+x²/t). No prime-gap moment beyond the first is used.

Across all starts in [X,2X], for each fixed i the sum of g_i over those starts telescopes and is ≤2X, since t≤log₂ X and the prime number theorem gives enough successors below 3X. Thus the total W=W_-+W_+ has mean O(log X · 2^(t/2) t^(1/4)) over prime starts, again by the prime number theorem. Markov at B times this scale makes the exceptional fraction O(1/B). In retained cones, the squared bound is O(B² (log X)² 2^t √t), less than 2X≤S for the displayed depth. Equivalently the exceptional proportion at a given t is O(min(1, 2^(t/2) t^(1/4) log X / √X)). This is a bound on *decodability*, not on the fraction of cones with any given apex value.

## What transfers

The [marked lattice card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) motivates retaining one common physical scale across the cone. The earlier [interval-dual proof](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md) suggests accounting for shared supports before summing local costs. The [November genesis audit](https://github.com/eliottcassidy2000/math/blob/3fb5a364f6e8acbcbef9dcf2bfc3940db2514941/05-knowledge/results/genesis_20261109/README.md) separates the identity of first creators from pooled counts; here the index of the middle mark, not a histogram of gaps, determines which pairs are closer. The [adjacent gap comparison](https://github.com/eliottcassidy2000/math/blob/65b19fe9f76dd06fcfaf9edb0ebf624edbe4a183/research/eta-prime-square-preserved-gap-order-through-64-bit.md) and [dyadic row parity](https://github.com/eliottcassidy2000/math/blob/93e2420f0b7a78ee91557c6d7f2bb79708e04c78/research/littlewood-gilbreath-eta-square-dyadic-lattice-parity.md) are separate observations: neither provides this integer read, and this density estimate requires neither comparison-sign nor dyadic-lattice hypotheses. The deterministic inequality was independently checked on 197,120 synthetic cell instances; the proof is exact and the density statement is analytical.
