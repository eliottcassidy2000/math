# Quantitative Fourier leakage: a marked integral concentration test

The [crown multiplier lift](https://github.com/eliottcassidy2000/math/blob/74c13ea0b50052177372d85c466154347884cc42/research/gilbreath-crown-multiplier-torsion-exclusion-all-multiplicities.md) concentrates a positive integral defect by exact comparison around finite Frobenius cycles. The following quantitative extension allows **missing local comparisons and a measured height/normalization leakage**, and then glues the same nonnegative defect across quotient charts. This is a finite arithmetic tensor model, not an absolute shtuka construction.

Let G be a finite abelian group of size N, E:G→Z_{≥0} with positive total mass m, and μ=E/m. Let σ permute its character group (e.g. a genuine scalar Frobenius action), and let nonzero complex numbers α_χ be the marked comparison eigenvalues in one frame. Suppose on a set Good of characters we certify
    r_χ = |α_{σχ}|/|α_χ| ≤ |μ̂(χ)|.
Let Bad be its complement, b=|Bad|, and let the *actual* positive logarithmic leakage on those omitted edges be
    L= Σ_{χ∈Bad} max(0,log r_χ).
These ratios must use the same α register at entering and leaving endpoints. Independently chosen local scalings do not telescope.

## Integral collision threshold
Because σ is a permutation, Σ log r_χ=0. Thus
    Σ_Good (1−|μ̂(χ)|²) ≤ 2 Σ_Good(−log r_χ) ≤ 2L.
Parseval with unnormalized characters gives
    η := 1−Σ_x μ(x)² = N^−1 Σ_χ (1−|μ̂(χ)|²).
This is the collision deficiency P(X≠Y) for independent μ samples. The simple bound is η≤(b+2L)/N. If E is not a single atom and m≥2, integrality gives η≥2(m−1)/m², since the largest sum of squares for a split positive integer mass is (m−1)²+1. Therefore
    (b+2L)/N < 2(m−1)/m²
forces exact concentration of E. Also max μ≥1−η. For m=1 concentration is automatic.

A sharper missing-chart bound: for any x≠y, full-character orthogonality gives Σ_χ(1−Re χ(x−y))=N. Each omitted term is at most2, so on Good this sum is at least N−2b. Expanding |μ̂|² as the two-sample characteristic function yields
    (N−2b) η ≤ Σ_Good (1−|μ̂|²) ≤ 2L.
Thus when b<N/2,
    L < (N−2b)(m−1)/m²
forces an integral single atom, regardless of the missing count alone. One can sharpen N−2b exactly by taking, over each possible nontrivial order d in G, the sum of the b largest values of 1−cos(2π k/d), each repeated N/d times, and subtracting its maximum from N. This retains the actual cyclic geometry of the missing comparisons instead of charging every one the worst possible factor.

When L=0, each good character has |μ̂|=1, hence all occupied sites agree under it. If Good contains more than N/p_min characters (p_min the smallest prime dividing N), no nonzero difference can be invisible on all of them. This yields concentration even when more than half the characters are missing, if the good set still exceeds the largest proper character annihilator.

## Local-to-global in the same marked frame
Let π_i:G→G/H_i with ∩_i H_i={0}. Push forward the **same** μ to μ_i and let η_i=1−Σ μ_i². Then
    η = P(X−Y≠0) ≤ Σ_i P(π_i X≠π_i Y) = Σ_i η_i.
Apply the previous Fourier leakage estimate independently on each quotient to bound η_i. If the sum of these bounds is below 2(m−1)/m², the original integral E concentrates, although no single chart need name its site. The union bound is sharp for a two-atom distribution whose difference is seen by just one of the quotient maps. If each quotient exactly concentrates, the corresponding lifted cosets have a common occupied site; trivial intersection gives uniqueness.

The hypothesis is really the same positive integral lift, not just consistent signed marginals. On C2×C2 the signed measure δ_(0,0)+δ_(1,1)−δ_(1,0)−δ_(0,1) vanishes under the two coordinate projections while nonzero globally. This is precisely the mixed defect a two-chart signed read can miss. Positivity plus the integer mass bound is the extra ingredient.

## Archive transfers
- [Zeckendorf–Ferrers norm-preserving sheet switches](https://github.com/eliottcassidy2000/math/blob/792610deb9361aa9885bafb6eb0cc9f898754fac/research/weil-zeckendorf-ferrers-three-norm-preserving-sheet-switches.md): three independent sign switches survive equality of global norms. Here the norm budget is carried on the same positive integral defect, and the collision test distinguishes missing signed directions from genuinely concentrated mass.
- [The signed Collatz wedge and Petersen first crossing](https://github.com/eliottcassidy2000/math/blob/792610deb9361aa9885bafb6eb0cc9f898754fac/research/collatz-marked-wedge-petersen-holonomy-and-first-crossing.md): coefficient contraction does not suffice without paying the additive carry on the same integer lift. L is an analogous explicitly accumulated budget; the theorem does not infer it from the orbit alone.
- [Neményi braid and Mac Lane marked pentagon](https://github.com/eliottcassidy2000/math/blob/792610deb9361aa9885bafb6eb0cc9f898754fac/research/nemenyi-isothermal-braid-pentagon-marked-tournament-tensor.md): endpoint equality can hide unbounded internal braid periods. Here a genuine matched edge ratio telescopes, while an arbitrary rescaling at each overlap may defeat the argument. This pins the comparison object before invoking global equality.

Absolute-shtuka direction: replacing finite σ-cycles by an arithmetic invariant probability space would still give telescoping upon integrating log-ratios if the same marked norm is integrable and preserved. An infinite orbit or sigma-finite measure without this control does not supply the inequality. The concrete target is a uniform bound on the sum of quotient leakage budgets as the integral mass m grows; the threshold scales as 1/m. No claim that the actual prime-side comparison meets it.
