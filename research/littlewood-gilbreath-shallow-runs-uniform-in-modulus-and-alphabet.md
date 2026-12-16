# Prime clusters force many shallow difference values, uniformly in the alphabet

This extends the [fixed-modulus actual-prime bound](https://github.com/eliottcassidy2000/math/blob/00d448d2ad1df1e7c498424829367c841106d2f1/research/gilbreath-unrestricted-gap-fixed-depth-residue-runs-uniform-upper-bound.md). Write F_0(i)=(p_(i+1)−p_i)/2 and F_(t+1)(i)=|F_t(i+1)−F_t(i)|.

**Two bounds for actual consecutive primes.** For fixed depth d and fixed k, a run of F_d taking at most k distinct **positive values**, with zeros also permitted, and starting at a prime ≤X, has length
`O_(d,k)(X^(21/40)/log X)`.
In particular this handles every binary alphabet {0,m}, uniformly in m, at that depth. Also, a constant-residue run of F_d has length `O_d(X^(21/40)/log X)`, uniformly in **all** moduli Q≥2, even if Q depends on X. Neither bound assumes any gap cap. They do not control a depth growing with X.

## Build a guarded cluster whose every prime subset has a positive shallow cone

Fix d and a positive integer L, and choose an integer B≥d+3. Select k₀ distinct offsets
`2L' (B^j−1)`, j=0,...,k₀−1, where L'≥L is a multiple of all primes ≤k₀. These offsets are admissible: small primes see a singleton, while large primes see fewer than p sites. Put D=max(offset). Force every other position in [0,D] to be composite by assigning it a distinct guard prime larger than D and applying CRT. All marked forms survive at those guard primes because their offset differences are nonzero and smaller than the guard prime. The resulting fixed linear forms satisfy [Alweiss–Luo, Theorem 4.1](https://arxiv.org/abs/1707.05437); choosing k₀ sufficiently large in terms of d gives at least d+2 primes in the translated template inside every interval of length C x^(21/40), for all large x. The fixed CRT modulus changes the constant C but not the exponent. Since the unmarked sites are composite, consecutive selected marked primes are consecutive in the full prime sequence.

For any increasing subsequence of the marked offsets, a gap ending at the index j is at most 2L' B^j. The next gap is at least 2L'(B−1)B^j. Consequently the positive initial half-gaps have successive ratios at least B−1, and all are multiples of L'. If a positive sequence has ratios at least R>1, its difference sequence is positive with successive ratios at least R−1: b−a≤b, while c−b≥(R−1)b. After at most d steps the guaranteed ratio is still at least 2, and all entries are positive multiples of L'. Every existing folded value through depth d in the selected cluster therefore lies in the fixed interval [L',D/2]. This assertion holds for *every possible prime subset* selected by Maynard's sieve, not just the full tuple or a guessed subset.

## Amplify to distinct values

Use k+1 such clusters with scales chosen successively so the intervals [L'_j,D_j/2] are pairwise disjoint (choose the lower endpoint of each new band above the previous highest upper endpoint). Put one guarded cluster in each of k+1 disjoint intervals of lengths comparable to x^(21/40). The total length is still O_(d,k)(x^(21/40)). Every row through depth d has a positive local cell in each band. If a putative run footprint reaches through that interval, these are k+1 distinct positive values in the run. By [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) the number of primes in the physical window is O_(d,k)(x^(21/40)/log x). The finitely many small starting primes are handled by the same fixed later cluster witnesses.

For uniformity in a single residue class, use two disjoint bands. Choose a fixed bound M larger than the upper endpoints of both bands. If Q≥M their anchors are distinct even modulo Q, so the same physical window breaks any constant-residue run. For 2≤Q<M apply the fixed-Q bound and take the largest of finitely many constants. This proves true uniformity in Q, not an ineffective assertion with a hidden modulus parameter varying with X.

## Limits and context

A single zeroth-row span cannot force many distinct folded values; the geometric template makes the *exact values* survive subselection and differencing. The result treats fixed shallow depth even where the admissible two-value alphabet is unknown in advance. The [Chase–Hunter–Tao inverse theorem](https://arxiv.org/abs/2607.08712) isolates shallow two-value blocks and zero runs as obstructions, but using this estimate to prove Gilbreath still requires quantitatively appropriate block thresholds, including growing depth and modulus/height scales, and the necessary prime-gap input. The exponent 0.525 is far from a logarithmic run bound.
