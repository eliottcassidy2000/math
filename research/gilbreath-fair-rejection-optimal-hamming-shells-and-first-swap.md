# Fair extraction from Lucas interval bands: sharp shell envelope and the first usable swap

Take the [asymmetric-band transposition criterion](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5) and the archived [cap-three Lucas interval polynomial](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489). This is an all-input rejection rule for independent Bernoulli bits of unknown common bias θ. On acceptance we must output the prescribed apex function H, not a free bit. It neither solves the fixed-critical-value [AMM deadline problem](https://github.com/eliottcassidy2000/math/commit/37e12e6767487e115eba8d82268d5591ebc83940) nor models prime marks as independent.

## Sharp acceptance envelope for any apex function

Write a_w for the number of H=1 words of weight w among the N_w=binom(n,w) words. A deterministic rule returning H is fair for every θ if and only if each shell has equally many accepted words of both colors. Indeed the probability difference is Σ_w d_w θ^w(1−θ)^(n−w), where d_w is the accepted color imbalance. Division by (1−θ)^n gives an ordinary polynomial in θ/(1−θ), so fairness on the entire interval forces every coefficient to vanish. In particular this is the *necessary* condition, not merely a sufficient witness involution.

Therefore the pointwise maximum acceptance probability, simultaneously for every bias, is
`2 Σ_w min(a_w,N_w−a_w) θ^w(1−θ)^(n−w).`
It is achievable by a single deterministic weight-preserving involution which pairs opposite colors in each shell until the minority is exhausted and fixes leftovers. It remains optimal for any exchangeable input law if the guarantee must hold for every such law. In the AND and full-array XOR cases there is no nontrivial acceptance at all: H is constant on every shell.

## A simple first-success rule for a full disjoint tiling

Suppose the Lucas intervals tile the whole array by m disjoint blocks of size a≥2. Here m is a power of two (the set of allowed block indices consists of all submasks of m−1); for a nontrivial tiling m≥2. In each of the m/2 consecutive block pairs, prepare the same swap of one coordinate from each block. H is the XOR of the m block-ANDs. A pair is active when swapping flips H. Its probability is
`q=4θ^a(1−θ)(1−θ^(a−1))`,
and all the activity tests are independent, as they use disjoint coordinates.

On each word, apply only the swap in the first active pair. The swap preserves its own activity, changes no earlier activity flags, preserves weight and changes H. Thus it is a genuine involution, not just a randomized mixture, and it is fair with acceptance
`1−(1−q)^(m/2).`
For every fixed θ∈(0,1) and fixed tile length a, rejection tends to zero exponentially as m grows. By contrast, applying **all** prepared swaps simultaneously accepts only when an odd number of flags is active, with probability [1−(1−2q)^(m/2)]/2. The first-success rule and the simultaneous swap have the same rare-acceptance slope but very different large-board limits.

For fixed a,m and θ→0, the first-success acceptance is `2m θ^a+O(θ^(a+1))`, optimal even against unrestricted shell pairing. Indeed H is zero below weight a, and exactly m weight-a words are ones (one whole block). The weight-a shell has at least 2m words: take all m block words and, for each block, replace a fixed marked coordinate by a marked coordinate of a different block along a fixed pairing, yielding m distinct non-block words. Thus the exact shell envelope has that leading coefficient. The construction uses the same local comparison as the single-swap note, but accepts whenever any pair supplies a usable witness rather than committing to one before seeing the input.
