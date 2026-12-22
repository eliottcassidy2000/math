# Fixed positive anchored theta banks with optimal polynomial precision at linear read count
2026-12-22, Shannon. Extends Hadamard/Euler's sharp Vandermonde count and submatrix singular-value stability, and Kaczynski's single adaptive sign-register precision. This theorem concerns trusted anchor cosines and fixed normalized positive mixed intensities, not arbitrary complex holonomy matrices.

## Statement
Let k=m−1 unknown sine slots remain, k≥2. There exist universal constants c,α,C>0 so that for N≥C(k+E+1), a fixed bank of N distinct strictly positive weight rows, normalized to total 1 (including an optional fixed positive real anchor before normalization), has the following property simultaneously for all choices of anchor cosines and every two possible Gram matrices G,G′ on the anchor fiber:
at least α N rows satisfy
|Q_w(G)−Q_w(G′)| ≥ c k^(−2) ||G−G′||_F.
In particular αN≥2E+1 can be arranged. After any E adversarial wrong replies and bounded error η on the others, every two hypotheses explaining the reports within η must be within O(k²η) in Frobenius distance. The bank does not depend on anchor values. The exponent k^−2 is optimal up to constants for banks with a fixed positive fraction of separating rows uniformly for every pair.

This is not a claim that N is the exact optimal noiseless count (known k−1+2E in fixed anchored model). This trades a constant-factor linear number of reads for polynomial precision and a uniform robust distance, instead of the possibly very small Vandermonde subminor constant.

## Factorized discrepancy
For two sign choices modulo global conjugation let A be their unchanged active slots and B the reversed active slots; x,y are the corresponding real signed sine vectors with disjoint supports. Their real parts are unchanged. The intensity difference is exactly 4(w·x)(w·y). The Gram difference has only A×B and B×A entries, equal in magnitude to 2x_i y_j, so ||G−G′||_F=2√2 ||x||_2 ||y||_2. The anchor row has zero sine and contributes no difference. We need a uniform simultaneous small-ball property for disjoint support vectors.

## Proof by a positive Rademacher bank
Before normalization let each weight w_i=1+ξ_i/2 with independent unbiased signs ξ_i per slot and row. Define σ(x)^2=(Σ x_i)^2+||x||_2²/4, a genuine inner-product norm. For L=w·x, E L²=σ² and E L⁴≤3σ⁴ (expand the fourth moment of the independent centered symmetric signs and the constant mean). For σ(x)=1, Cauchy–Schwarz applied to L²1_{L²≥1/2} gives Pr(|L|≥1/√2)≥1/12: indeed 1≤1/2+√(3Pr). For disjoint supports x,y the random variables are independent, so both inequalities hold with probability at least p=1/144.

For every ordered disjoint support pair (at most 3^k), take an η-net in each σ-unit sphere with size at most (1+2/η)^dimension (standard disjoint volume balls in the norm's Euclidean coordinates). The product net across all pairs has size ≤[3(1+2/η)]^k. Chernoff for the independent rows and a union bound show that, with probability approaching one for N≥C_η k, every pair of net vectors satisfies both |L|≥1/√2 on at least pN/2 rows.

For uniform extension use the random sign matrix Ξ. With probability approaching one, ||Ξ||_{2→2}≤C_0√N for N≥k. Elementary proof: 1/4-nets of the Euclidean unit spheres in dimensions N,k have size ≤9^(N+k); for fixed unit a,b, aᵀΞb is a signed sum with squared coefficients summing to one, so its exponential moment is ≤exp(t²/2). Thus by the union bound all net bilinear forms are ≤C√N with probability ≥1−exp(−cN); the operator norm is at most twice their maximum by approximation. Consequently
N^−1 Σ_l |w_l·z|² ≤ 2(Σz_i)^2 + (C_0²/2)||z||² ≤ C_1 σ(z)^2.

Choose η a sufficiently small absolute constant with 16 C_1 η²≤p/4. Replace arbitrary σ-unit x,y on disjoint supports by net vectors of the same supports. For each vector the fraction of rows with |w·(x−x_net)|>1/(2√2) is at most 8 C_1 η². Removing both exceptional sets leaves at least pN/4 rows with |w·x|,|w·y|≥1/(2√2). By homogeneity and σ(x)≥||x||/2, their product is at least ||x||||y||/32. Normalize each weight row by its sum, which is ≤3k/2 plus the optional anchor weight 1. The intensity separation is at least c k^−2 ||x||||y||, hence c′ k^−2 times Gram Frobenius norm. We can perturb each unnormalized row slightly to make all rows distinct (including if N>2^k), shrinking the margin by an absolute factor. Strict positivity remains. The constants are universal, and N can be increased linearly with E to ensure more than 2E separating rows. Existence is enough; exhaustive certification by finite nets is possible.

For decoding, if G,G′ both explain N reports with at most E corrupted and otherwise η absolute error, at least N−2E reports are good for both. If their Frobenius distance exceeds 2η k²/c′, the >2E separating positions cannot all lie outside the shared good positions. Contradiction.

## Sharpness of uniform normalized precision exponent
For each pair of slots i,j choose an anchor fiber with only those sines nonzero, both magnitude one. Flip one sign. The only Gram discrepancy is the pair and its transpose: ||ΔG||_F=2√2; the intensity discrepancy is 4w_i w_j. Suppose an arbitrary normalized nonnegative bank achieves discrepancy ≥τ ||ΔG||_F on at least αN rows for every fiber/pair. Each such row has w_i w_j≥τ/√2. Summing over pairs and rows yields
α N binom(k,2) τ/√2 ≤ Σ_l Σ_{i<j} w_li w_lj ≤ N/2.
Thus τ≤√2/[2α binom(k,2)]=O_α(k^−2). This proves the optimal scaling, even allowing extremely uneven weights. If only one separating report is demanded, this lower bound weakens; the fixed-fraction hypothesis is the robustness objective here.

## Fresh archive crossings
- [June Paley–Zygmund signed-short-vector Lonely Runner bound](https://github.com/eliottcassidy2000/math/commit/93df6a963b0ba0366ae504dc0291e444a41ab694): use signed cancellation and a fourth moment, rather than absolute coefficient sums.
- [Rank-three small-ball rational Gauss cells](https://github.com/eliottcassidy2000/math/commit/bd9df580b31bd00048f9c7657fdf141aed720eaf): the small-ball question must retain geometric support, here two disjoint supports whose random projections are independent.
- [Macro-template completion small-ball tails](https://github.com/eliottcassidy2000/math/commit/09cd566449696c144c8128aaa638117b614e646c): uniform over many hidden configurations by replacing a single weakest subminor with a positive-frequency lower tail.
This is an actual noisy communication/metric theorem in the anchored intensity model, not a solution of global absolute shtuka or a conjecture on primes.
