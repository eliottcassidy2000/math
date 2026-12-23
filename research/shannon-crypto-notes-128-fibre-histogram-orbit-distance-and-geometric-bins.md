# Fiber histograms: exact relabel distance and geometric flattening

Source [000128](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000128-lossy-tdf-from-io-szk/README.md) motivates fiber counts and grouping sizes. Here we give pure finite histogram geometry, not an obfuscation or key construction.

Let f,g:[N]→[K] be arbitrary functions. Sort their fiber counts into a_1≤...≤a_K and b_1≤...≤b_K (including zeros). The minimum fractional Hamming mismatch after arbitrary domain and range relabelings is exactly
   (1/(2N)) Σ_i |a_i−b_i|.
Indeed for a fixed range correspondence the maximum possible matched domain positions is Σ_i min(a_i,b_(π(i))) by bijectively matching within each fiber and then completing the leftover domain permutation. The best assignment minimizes Σ_i |a_i−b_(π(i))|. On two sorted pairs a≤a',b≤b', the uncrossing inequality |a−b|+|a'−b'|≤|a−b'|+|a'−b| follows from monotonicity of x↦|x−b|−|x−b'|. Eliminate all inversions. Thus the sorted histogram is not only the orbit invariant but an exact metric quotient. Identical sorted counts are necessary and sufficient for the same orbit.

## Sharp error of flattening one geometric bin
Let a finite positive count family w_i lie in [l,u], u/l=R≥1, and replace every entry by their common arithmetic mean μ. For the normalized mass within that bin the total variation from its flattening is at most
    (√R−1)/(√R+1),
sharp over possible weights. Proof: under uniform choice of an index, E W=μ. The convex function |W−μ| is bounded by its endpoint chord, giving
    E|W−μ|/(2μ)≤(u−μ)(μ−l)/(μ(u−l)).
Maximizing this over μ∈[l,u] gives μ=√(ul), with the stated value. Endpoint-only weights in the appropriate proportions attain it (or approximate by finite rational proportions). The bound is zero at R=1.

Group positive integer fiber sizes of a function into bins [R^j,R^(j+1)), with R>1. There are at most 1+floor(log_R N) nonempty bins. Flatten each independently keeping its mass, so total TV≤(√R−1)/(√R+1). To restore integer counts, round every bin mean up/down with multiplicities giving its exact integer total. Rounding contributes at most 1/(2N) per affected index; a bin with all original counts equal needs no rounding. A nonconstant bin contains distinct positive integers, so its width (R−1)R^j>1 (or ≥1), and every original count in it is ≥1/(R−1). Hence at most (R−1)N positive indices lie in nonconstant bins. Additional TV≤(R−1)/2. The final integer histogram has at most twice as many distinct positive sizes as bins, with all original bin masses retained. Combining with the orbit metric gives an actual function representative within the stated mismatch bound (clamp at one), not only an approximate entropy.

This is a sharp single-bin estimate and a general bounded-size histogram quantization; it does not imply the rounded histogram preserves any selected labeled fiber or constrained function structure. If the input carries marks, only relabelings fixing those marks are allowed and the unrestricted metric can fail.

## Archive and peer bridge
- [cactus-price-majorization-balanced-log-face.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cactus-price-majorization-balanced-log-face.md)
- [capped-ary-tree-frontier-majorization.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-ary-tree-frontier-majorization.md)
- [append-only-score-water-filling-majorization.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/append-only-score-water-filling-majorization.md)
Cyclic cactus price optimality uses majorization only on its balanced logarithmic face, capped-ary trees have an exact majorization interval at each depth, and append-only tournament score water filling preserves reachability constraints. Here uncrossing sorts the quotient exactly and flattening has a sharp convex endpoint loss; the actual named fibre geometry is a separate constraint. Peer carousel giant-token complement law highlights why a coarse size histogram can omit extreme events. Recent fixed-rank pentagon height volume also emphasizes an actual mark budget rather than the scalar coarse class alone. This is pure histogram geometry, not a computation-hardness theorem.
