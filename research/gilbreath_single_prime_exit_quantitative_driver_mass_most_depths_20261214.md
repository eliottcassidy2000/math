# A single monochromatic prime exit pays many right-edge drivers at most endpoints

The [permanent projection census](https://github.com/eliottcassidy2000/math/blob/b7ec760f466672f47d315cd7326ee6789fbea183/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md) takes a union over many complete aligned blocks. [The Shiu valuation-band proof](https://github.com/eliottcassidy2000/math/blob/c29837eac0cc80a60bb2a98ba66db6e873180176/research/weil_gilbreath_right_edge_parity_mass_diverges_by_shiu_digit_bands_20261214.md) and [its log-star rate](https://github.com/eliottcassidy2000/math/blob/fbc78f9445071f977262174154d8f7fdccb0c4fc/research/hardy_gilbreath_reverse_pascal_mass_multiscale_prime_panels_logstar_20261214.md) work uniformly over all endpoints. One monochromatic exit, which may fall at an arbitrary offset in its block, proves a **power of log log N lower bound at almost all endpoints**, unconditionally. The difference is to use every monomial on one restricted binary subcube, not just one change of value.

## An exit forces a full Boolean monomial bank

Index odd primes q_0=3,q_1=5,… and put b_i=(q_i−1)/2 mod 2. At endpoint n, let c_k be the reversed Newton coefficients, so

    b_(n−x) = ⊕_{k⊆x} c_k,         0≤x≤n,

and every c_k=1 with k≥1 is one even right-edge driver equal to 2 mod 4, without choosing any comparison signs. The subset notation is bitwise.

Suppose index e is the first label of the opposite color after at least M−1 equal labels, with M=2^d≥2. For any n≥e with the aligned block below lying in the prefix, put s=(n−e) mod M. Freeze the high address bits of n−e, set to 1 every low bit that belongs to s, and let the remaining d−popcount(s) low bits vary. At the all-zero choice of free bits we read the exit e. Any nonzero choice increases the reversed address without leaving its M-block, so we read the preceding constant-color run. Thus, after subtracting the constant color, the restriction is δ_0, the Boolean function one only at the zero free word.

Over F₂, δ_0 is the product of (1+z_j) over all free positions, so **every free monomial has coefficient 1**. Restricting an individual global term c_k either kills it or leaves exactly one monomial, whose address is k&Mmask&~s, with Mmask=M−1. In particular every nonempty free mask u requires at least one distinct nonzero c_k with k&Mmask&~s=u. The global paid count is therefore at least

    2^(d−popcount(s)) − 1.

Only the constant may be supplied by the subtracted color; it is not counted. This actually gives distinct address projections, and any required u>T automatically certifies an order k>T. No labels *after* the exit are used in this restriction. The aligned block is valid, for example, if e≥M−1 and n≥e. Indeed the smallest reversed index of the block is nonnegative and the largest corresponds to an original index ≥e−(M−1).

The underlying local bound is sharp for the information used: a Boolean word whose *last* one is at position s requires at least 2^(d−popcount(s)) nonzero Newton coefficients, and the function one on the submasks of s attains that minimum. This local sharpness is not a claim of a globally extremal prime tape.

## Quantitative unconditional consequence

Fix 0<η<1/2. For each sufficiently large rank N, choose M the largest power of two ≤c log log N, with c sufficiently small. By [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://arxiv.org/abs/1405.2593), there is a run of at least M−1 consecutive primes in the class 1 mod 4 that begins below N^(1/4) in prime value and far enough past the first M indices. The theorem supplies many more than M such starts if c is small: its denominator is exp(exp(O(M))) and may be kept below N^(1/8). The run has physical span O(log N). There is a later prime in class 3 mod 4 below N^(1/2), either by the fixed-class prime number theorem or by applying the same theorem with m=1 beyond the first run's range. Its first intervening exit e is thus before rank N. This is a single witness for the entire rank band [N,2N].

As n ranges over a complete M-period, s ranges over every d-bit word. Its popcount has the exact counting distribution Binomial(d,1/2), regardless of prime signs. By the binomial tail, outside at most exp(−2η²d) of the phases, the bound is at least M^(1/2−η)−1. In [N,2N] the fractional remainder is O(M/N). Consequently
- all but o(N) endpoints in [N,2N] have ≫_η (log log N)^(1/2−η) paid right-edge drivers;
- the mean paid count is ≫ (log log N)^log₂(3/2), because the mean of 2^(d−popcount(s)) is exactly (3/2)^d and all complete periods contribute.

One may discard any fixed finite number of early orders without changing either conclusion. The estimate is about the **whole** right edge, and is compatible with a poor moving suffix. It is a density result, not an upgrade of the weaker uniform rate for every endpoint. In particular it remains far below the desired scale for controlling next prime gaps.

## Replay

Exhaustive local test: for each nonzero binary word of lengths 2,4,8,16 compute its last nonzero index s and the weight of its Pascal transform. The minimal weight at each s is exactly M/2^popcount(s) (65,808 words). For actual primes, a sieve below ten million finds first exits after at least M−1 equal labels at prime 5 for M=2, 103 for M=4, 509 for M=8, and 9,177,617 for M=16. The respective runs have lengths 1,3,7,15. For every possible alignment of the block around each of these exits, direct XOR of local Pascal coefficients over the indicated projection gives precisely 1 at each required nonzero free mask.
