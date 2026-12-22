# Same framing entropy, different binary rounding constants

**Status: proved for the 1440 phase witness.** For correlated triangle/cube patterns that are uniform inside each clique, the optimal nested label remains the majorizer. Unlike the binomial source, there is no universal constant for Huffman excess over entropy. For each 0≤θ<1 I construct sources with H(K)→∞, and even the same leading mean and variance of the triangle count K as independent windows, for which the excess tends to

    R(θ) = 2 − 2^(1−θ) − θ.

At θ=0 the limit is zero; at θ=log₂(2 ln 2) it is about 0.08607133 bits. In between, this gives every limit from zero to the maximum of R. These sources are abstract switch-word distributions, not proposed prime distribution models.

## A correlated count with an almost fixed binary phase

Use the [correlated nested-label theorem](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md). Conditional on count K=k, its majorizing label I is uniform on [A_k], where A_k=2^(m−k)3^k. Set α=log₂(3/2). Take convergent denominators d→∞ of α, so ||dα||<1/d, and N=2^floor((log₂d)/2). Give K equal mass on

    k_j = u + jd, j=0,…,N−1.

Any one triangle/cube pattern for each k_j suffices: choose words uniformly inside one product clique of that pattern. Choose u so that uα has circular fractional part tending to θ. Even if u must lie in a prescribed interval of consecutive integers of length tending to infinity, this is possible: a sufficiently long finite segment of an irrational rotation is an ε-net and remains one after translation.

For example, choose m nearest (4/9)d²(N²−1) and u within O(d) of 3m/4−d(N−1)/2, using the rotation in a length-d interval. All k_j lie in [0,m] for large d. Then E[K]=3m/4+O(d)=3m/4+o(√m), Var(K)=d²(N²−1)/12=3m/16+O(1), and H(K)=log₂N→∞. Nonetheless every component information phase log₂(N A_{k_j}) tends uniformly to θ modulo 1, since max_j j||dα||≤N/d→0.

## The label almost always reveals its count

Write b=(2/3)^d. Given K=k_j with j≥1, the chance I lies in the preceding alphabet is b exactly. Estimate K by the least compatible k_j: error ≤b, hence H(K|I)≤h₂(b)+b log₂N=o(1) (condition on the error indicator). On the band A_{k_(j−1)}<I≤A_{k_j}, its label mass is

    p_i = (1/(N A_{k_j})) · (1+b+⋯+b^(N−1−j)).

Use A_{k_(−1)}=0. Thus also the actual label's phase {−log₂p_i} tends uniformly to θ on the circle. The total entropy is log₂N + E[log₂A_K] + o(1), by the chain rule.

## Sharp prefix rounding on that phase

For the upper bound, encode (K,I) using log₂N bits for K and the optimal binary uniform-alphabet prefix for I conditional on K. For an alphabet of size A, putting lengths floor(log₂ A) and ceil(log₂ A) on a complete binary tree gives length log₂ A + R({log₂ A}). Therefore this prefix for (K,I) costs H(I)+R(θ)+o(1). To get a prefix for I itself, for each i keep a shortest codeword among its possible pairs (k,i). They are a subset of a prefix code, and this can only lower the mean length. R extends continuously to the circle.

For the lower bound, set μ=2^(1−θ) and s_i=−log₂p_i. Kraft's inequality gives, for every integer prefix length assignment ℓ_i,

    E[ℓ]−H(I) ≥ E[f_μ(s_I)]−μ,
    f_μ(s) = min_(l∈ℤ)(l−s+μ·2^(s−l)).

Indeed add μ Σ_i 2^(−ℓ_i) before minimizing separately, using Σ_i 2^(−ℓ_i)≤1. The function f_μ is continuous and 1-periodic: locally a finite number of integer choices can minimize. At phase θ the two adjacent integers tie and f_μ(θ)=2−θ. Thus the lower bound tends to 2−θ−μ exactly, proving the claimed limit. Majorization identifies the same optimum over all checksum colorings.

## Dictionary

- The [uniform-window entropy constant](https://github.com/eliottcassidy2000/math/blob/23fe4c4c1330294b806d5e2bb889e9d04566bd41/research/hardy-gilbreath-joint-erasure-entropy-constant.md) reads a geometric carry from a densely occupied count range. Here a wide count mesh makes the carries vanish while a convergent of the same irrational rotation locks the code phase.
- The [Ferrers square-sum fork](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) separates the phase clock from the live carry; those are likewise separate variables here.
- The [pants seam](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/pants_boundary_holonomy_20261011b.md) warns that keeping a total measure and its first moments does not preserve how marked pieces glue. Here retaining the first two count moments still does not retain the fractional binary information phase.
