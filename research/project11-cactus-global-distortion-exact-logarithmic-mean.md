# Exact all-depth cactus price distortion: the logarithmic mean

For the [globally bounded price distortion model](https://github.com/eliottcassidy2000/math/blob/553ce9e455aa4546bbb3aef33a9a095736012185/research/project11-cactus-all-pairs-distortion-cyclic-price-witness.md), require the cross-ratio of any two active rows and any two edges of each cycle to be at most K. With arbitrary depth, row prices and cycle sizes, the **sharp supremum** of common/separate cost is

    L(K) = (K−1)/log K,    L(1)=1.

The rotating cycles approach it. This proves the unrestricted upper bound; the [equal log-row-sum hypothesis](https://github.com/eliottcassidy2000/math/blob/1ae7da55c807a5d8a0f58897a2b90951d6df1269/research/gauss-project11-cactus-balanced-log-optima-all-cyclic-sizes.md) is not needed. For a fixed number m of cheapest-edge classes with **equal total class weights**, even noncirculant prices obey the sharp finite bound (1/m) Σ K^(r/m). The unrestricted finite-m sharp value with unequal class weights is not asserted here.

## Center by the actual weights, then undo the center in the readout

On one cycle, divide each active price row by its own minimum and give the row weight proportional to that minimum. Only columns chosen as cheapest by some row are needed for an upper bound. Obtain a square matrix T by indexing these columns by the cheapest edges and averaging the rows with a given chosen cheapest edge using their row weights. This preserves diagonal 1 and entries ≥1. It also preserves the cross-ratio: average T_(i,k) T_(j,l) ≤ K T_(i,l) T_(j,k) over independent rows i,j in the two groups; both sides factor into the row averages. Let ν_i be the resulting class weights, summing to one. The ratio to bound is now at most min_j Σ_i ν_i T_ij.

Assume K>1 and write d_ij=log_K T_ij. Put r_i=Σ_j ν_j d_ij and D_ij=d_ij+r_j−r_i. The centered matrix may have negative entries, but its diagonal is still zero, its cross-ratio is unchanged, and its ν-weighted row sums are equal. The original triangle slack bound

    A_ijl = D_ij+D_jl−D_il ≤ 1

is unchanged by the center, as is D_jl+D_lj≤1. The exact balancing equation is Σ_l ν_l A_ijl=D_ij.

For any fixed row i and weights 0≤u_j≤ν_j with total t, multiply by u_j and sum. On the internal part u_j u_l the differences D_ij−D_il cancel, leaving at most (t²−Σu_j²)/2 by the inverse-pair bound and zero diagonal. On the other part u_j(ν_l−u_l) the triangle bound costs at most t(1−t). Therefore

    ∑_j u_j D_ij ≤ t−t²/2−(1/2)∑_j u_j² ≤ t−t²/2.

The RHS without the last term is the integrated upper quantile of a uniform variable on [0,1]. Allowing fractional u proves weak integral majorization of the weighted row by this uniform law. Equivalently it compares every positive-part integral because sup_u Σ u_j(D_ij−z) yields the Σν_j(D_ij−z)_+ test. Increasing convex functions preserve the upper expectation, giving

    Σ_j ν_j K^(D_ij) ≤ ∫₀¹ K^t dt = L(K).

If ν_j=1/m, retain the squared term for full prefixes in a sorted row. This gives the discrete rotating-row majorization (the same integral inequality on each linear interval follows from its endpoints), and replaces L(K) by its finite-m Riemann sum.

The last step is crucial when the r_i differ: choose the common column with probability β_j=ν_j K^(r_j)/Σ_l ν_l K^(r_l), not with probability ν_j. Then

    E_β [Σ_i ν_i T_ij]
      = [Σ_i ν_i K^(r_i) Σ_j ν_j K^(D_ij)] / [Σ_l ν_l K^(r_l)]
      ≤ L(K).

Thus the exact factor introduced by balancing cancels, without assuming equal log row sums. This is a [coherence-versus-cost correction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the normalized comparison and the sampling measure must be transported together. Apply the bound cycle by cycle (bridges require no repair); the lower bound uses the earlier rotated prices on a single cycle. For K=1 all normalized entries in the compressed square equal one by the diagonal cross-ratios, giving equality directly. This is a finite selector theorem, not integral descent or a shtuka construction.
