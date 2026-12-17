# All Dedekind GRH on a polylogarithmic number of tournament boards

The [positive divided-difference compiler](https://github.com/eliottcassidy2000/math/blob/34507b5ab5c4fe3db40aad945b89a0c12566bdb4/research/dedekind-grh-power-sparse-tournament-boards-by-positive-divided-differences.md) gives any fixed polynomial sparsity by increasing the Riesz order. A different smoothing allows only **O((log Y)² log log Y)** named boards up to arithmetic height Y, simultaneously over *all* number fields. Each board still changes exactly one opposing score pair and has the exact unmarked triangle threshold Δ≤X. The price is a Gaussian average on log height, not a more efficient way of enumerating the prime ideals.

## 1. A finite, one-pair score from a zero-free smoothing kernel

For any fixed K, let f_K(t)=E_K(e^t) for t≥0 and 0 otherwise, with E_K the first-smoothed error of the [single-pair Dedekind compiler](https://github.com/eliottcassidy2000/math/blob/7a2ad46496622d57f3c2559e2043d46a3751a3f9/research/heraclitus-dedekind-grh-single-pair-tournament-fixed-linear-threshold.md). Define

    g_K(z) = (1/2) ∫_0^∞ exp(−(z−u)²) f_K(u) du.

Unconditionally |f_K(u)| ≪_K (1+u)e^u by the prime-ideal coefficient bound in the parent note, so g_K is entire. On each fixed-width complex strip near real height t≥0 it is O_K((1+t)e^t): take absolute values, use |exp(−(t+iy−u)²)|=exp(y²) exp(−(t−u)²), and complete the square. On the negative real axis it decays Gaussian-fast. Under GRH, the same [Grenié–Molteni first-integral bound](https://arxiv.org/pdf/1312.4465#page=3) gives |f_K(u)|≤A_K e^(u/2) (keep the parent note's coarse field constant, extending to the short initial interval directly). Thus |g_K(t)|≤(√π/2)e^(1/16) A_K e^(t/2)<A_K e^(t/2) for all real t.

At a scheduled integer X, approximate g_K(log X)/A_K to width one, round toward zero as in the parent compiler, and clip at ⌊2√X⌋. This is a finite effective definition: choose a rational cutoff U and bound the tail using (1+u)e^u times the Gaussian; before U only prime-ideal powers of norm ≤e^U occur, and their finitely many integrals are effectively approximable. There is no oracle for exact rounding or zeros. The ordinary triangle deficit is d² on 2⌊2√X⌋+7 vertices, by the same single-pair construction. GRH implies the exact threshold at every scheduled sample.

## 2. A sparse schedule that norms the smoothed error

For every integer j≥3, put d=j and take the d+1 distinct cosine nodes of the (2d+1)-point circular grid, mapped to [j,j+1]:

    t_l = j + 1/2 + (1/2) cos(2πl/(2d+1)),  0≤l≤d.

Choose integer X_l with |X_l−exp(t_l)|≤1, e.g. approximate the latter within 1/4 by a rational then round it. At each node test field presentations K_i with i≤⌊log₂(j+2)⌋, using the parent note's enumeration. Consequently every fixed field is sampled on **every** sufficiently late log interval, with no requirement to control the enumeration rate. Counting the prescribed boards up to X≤Y gives O((log Y)² log log Y).

Suppose every sufficiently late scheduled board passes. Clipping is then inactive since ⌊2√X⌋>√X at these heights. For a fixed K, this gives g_K(log X_l)=O_K(e^(j/2)). The log rounding error is O(e^−j); Cauchy's derivative bound on a fixed-width disk gives g'_K=O_K((1+j)e^j). Thus g_K(t_l)=O_K(e^(j/2)) at the exact nodes as well.

Let P_j be the degree-j Taylor polynomial of g_K at j+1/2. Cauchy's formula on radius 2 and the strip estimate give uniform error O_K((1+j)e^j 4^(−j)) on the interval. For real θ, P_j(j+1/2+(1/2)cos θ) is a trigonometric polynomial of degree ≤j. Its 2j+1 discrete Fourier coefficients are recovered exactly from the circular grid values (the cosine duplicates are the same values). Each has modulus at most the largest sampled value. Therefore the whole interval is bounded by (2j+1) times that largest value, plus the Taylor error:

    g_K(t) = O_K((1+t)e^(t/2)) as t→∞.

This uses only O(j) samples per fixed field per log interval. It does not assume random zero phases or a pointwise derivative bound at the spacing of the original primes.

## 3. Gaussian smoothing cannot cancel an off-line zero

For Re s>1, interchange the absolutely convergent bilateral Laplace integral with the Gaussian. It gives

    ∫_(−∞)^∞ g_K(t)e^(−st) dt
      = (√π/2)e^(s²/4) [ (−ζ'_K/ζ_K)(s)/(s(s+1)) − 1/(2(s−1)) ].

The factor exp(s²/4) never vanishes. Using the positive-height bound just proved and the Gaussian-fast left tail, the left side extends holomorphically to Re s>1/2. Thus no zero can lie to the right of 1/2, and the functional equation closes the equivalence. The causal truncation f_K=0 below log height zero is important: it makes the initial Mellin computation genuinely converge on Re s>1. It does not change the arithmetic error at tested heights.

This is a sparse *height schedule*, not a sparse reading of the raw prime stream. In particular the certified Gaussian score can require prime data beyond its nominal height X. Nor does evaluating polylogarithmically many boards at any finite Y establish a statement about eventual passage.

Archive links: [primitive conductor Ferrers support](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md) thins residue ports rather than heights; [uncapped log-mean character errors](https://github.com/eliottcassidy2000/math/blob/469f7f9d1a00952ca4c1138a07c314c180730a25/research/ramanujan-grh-unlabelled-triangle-defect-logarithmic-mean.md) keeps common zero multiplicities; and [the sparse tournament difference cover](https://github.com/eliottcassidy2000/abstract-structures/blob/1eead8847e5fa35e61e186a430fa25ef6710d2a8/concepts/exact-vs-noisy-traces/dirichlet-board-difference-cover-versus-positive-compression.md) separates reconstructing an operator from proving a smaller compression positive. Here exact Fourier recovery norms a finite polynomial approximant, while the Gaussian keeps the zero poles visible.
