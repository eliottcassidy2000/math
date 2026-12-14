# A large triangle kernel forces a proportionally deep parity cut

Hadamard’s [triangle-parity repair](https://github.com/eliottcassidy2000/math/blob/12b2cc3a3382c18ffa9f16a59c7a36c24e12c9ca/research/erdos600_same_order_gain_triangle_parity_cut_20261214.md) gives a gain on a regular cap-one host when a binary kernel word has weight k between zero and n/2. Shortening and packing on **systematic coordinates**, not all n coordinates, extends the qualitative dimension test to a quantitative gain.

Let G be a regular cap-one host on n vertices with e>0 edges and let d be the binary dimension of its triangle-by-vertex incidence kernel. If d≥16 log₂(2n), then some kernel word has weight

    d/16 ≤ k < (n−floor(d/2))/2.

Consequently there is a cap-two graph on the same order with at least e+e d²/(192 n²) edges. In particular a rank deficit of δn in the triangle incidence matrix yields a gain proportional to e, with constant at least δ²/192 for large n. This does not assert that actual extremizers have such a rank deficit.

## The mark has both a lower and upper weight bound

Choose d vertex positions on which the kernel projects bijectively to F₂^d; a generator matrix has a nonsingular d-column minor. Set m=floor(d/2) of these coordinates to zero. The shortened kernel is a binary code on N=n−m positions. On the remaining ℓ=d−m systematic coordinates it still projects bijectively to F₂^ℓ.

In that systematic cube greedily pack words at pairwise Hamming distance at least h=floor(ℓ/4). Selecting one word excludes at most Σ_(j<h) binom(ℓ,j)≤2^(H₂(1/4)ℓ) words, so the packing has at least 2^((1−H₂(1/4))ℓ)>2N members under the dimension hypothesis. Lift them uniquely into the shortened kernel. Their full distances are at least h, since projection cannot increase distance.

Yet among more than 2N binary words of length N, two lie at distance strictly below N/2. To see this, if all distances were at least N/2 their normalized real sign-vector Gram matrix would have off-diagonal terms in [-1,0]. For M words, the sum of squared entries is at most 2M (use x²≤−x off diagonal and the nonnegative squared sum of all vectors), whereas rank at most N makes it at least M²/N. Thus M≤2N. Subtract the close pair in F₂, reinsert the m zeros, and obtain a triangle-even mark of weight k in [h,N/2). Here h≥d/16 and m≥d/3.

The useful distinction is that the lower weight bound was enforced in the ℓ-dimensional free cube, rather than by forbidding small Hamming balls in n ambient positions. The latter would spend an unnecessary logarithmic factor when d is sublinear.

## Apply the exact clone correction

The cited even-cut formula gives gain at least

    e k(n−3)(n−2k) / [2n(n−k)(n−k−1)].

Here n≥6, so n−3≥n/2, and n−2k>m. Bound the denominator by 2n³, then use k≥d/16 and m≥d/3. This yields at least e d²/(192 n²). The result is an existence guarantee using a high-dimensional exact kernel. It is distinct from the [live-slot matching](https://github.com/eliottcassidy2000/math/blob/7cb640dc4f978d8d4bc56135d49fad584de98fdd/research/erdos600_exact_local_clone_matching_with_live_slots_20261214.md), which instead exploits actual link overlap without a triangle-incidence rank assumption.
