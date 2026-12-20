# Sharp-subsequence lobe masses have half the ambient dimension

For one genuinely nondyadic compact lobe, [the lacunary example](https://github.com/eliottcassidy2000/math/blob/6cf985e8d5c716da35dff6abd59733f721a38fa4/research/erdos-935-diamond-nondyadic-lobe-lacunary-register.md) and [the good-depth criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/acc7eeb85e8be28e24c5c57ecc8574161f1e6e3d/abstract-concepts/erdos935-nondyadic-lobe-good-depth-density.md) separate sharpness on a sparse subsequence from sharpness at each depth. With \(r\) independent compact two-lobe fixtures, the dimension of the vector of masses admitting sharpness along a *common* infinite subsequence is exactly \(r/2\). Moreover each nondyadic coordinate of such a vector forces the maximal possible recurring disagreement of its associated wrapped-grid phase.

## Geometric size, and actual entropy sharpness

Give each of the \(r\) fixtures a separate equal-mass dyadic parent in a fixed compact metric interval in \((0,1)\), and use the earlier two-lobe arrangement affinely in each parent. Vary the \(r\) first-lobe masses freely in open subintervals of their permitted ranges. A register with a sharp subsequence has exactly fair prefixes at every fixed depth, and the compact gap lower bound therefore gives a common \(C\) and infinitely many \(B\) with
\[
 \max_j\|2^B m_j\|_{\mathbb R/\mathbb Z} \le C2^{-B}.
\]
For each \(B\), the vector is constrained to \(O(2^{rB})\) cubes of side \(O_C(2^{-2B})\). The Hausdorff covering series converges for dimensions above \(r/2\); take a countable union over integer \(C\). The same upper bound holds if one assumes just the optimal order at the common sampled depths *and* fair prefixes. This is a synchronized [dyadic shrinking-target](https://www.impan.pl/shop/en/publication/transaction/download/product/83089#page=14) calculation.

For the lower bound choose a superlacunary sequence \(B_i\), with \(\sum_{k<i}B_k=o(B_i)\), and integers \(e_i\to\infty\) with \(e_i=o(B_i)\). In all coordinates force digits from \(B_i+1\) through \(2B_i+e_i\) to be zero. Fix a short initial word in each coordinate to stay in the required open box. The lower limiting proportion of free digits is \(1/2\): it reaches its minima at the ends of forced blocks, where the current block dominates all earlier ones. Independent fair bits on the free coordinates give dyadic cube mass \(2^{-rF(n)}\) at level \(n\), with \(F(n)\) the free-digit count. Any ball of radius \(2^{-n}\) meets at most a bounded number of those cubes, so for every \(d<r/2\) the mass-distribution principle gives dimension at least \(d\). Each coordinate is nondyadic almost surely under this measure.

In each fixture concatenate the lobes as in the single-lobe construction. One bridging bucket per fixture pays \(O(2^{-B}\|2^Bm_j\|)\) in extra entropy inside its compact parent. At \(B_i\) this is \(O(2^{-2B_i-e_i})\). All remaining ordinary buckets outside those seams furnish the uniform-band leading term, leaving the tail of the register unchanged. Thus one fixed joint register attains sharpness in the actual limiting entropy model at these depths, not merely the flat quadratic approximation. The construction uses finitely many fixtures.

## The same bits give maximal recurring phase disagreement

On any nondyadic coordinate, the necessary shrinking-target condition forces arbitrarily long constant binary runs: after a good \(B\), the next \(B-O(1)\) digits are all zero or all one. Since the coordinate is nondyadic, the beginnings of such runs go to infinity and, except for a possible initial run, are preceded by the opposite digit. At the depth just before that opposite digit, the remainder \(\{2^n m_j\}\) begins with a one followed by a long string of zeros, or a zero followed by a long string of ones. Both approach \(1/2\). Consequently
\[
 \limsup_{n\to\infty}2\|2^n m_j\|_{\mathbb R/\mathbb Z}=1 .
\]
By [Hardy's exact wrapped-grid matching](https://github.com/eliottcassidy2000/math/blob/e81d16b677ca96058aa52748199c69ac2085e63b/research/hardy-erdos935-wrapped-binary-default-phase.md), this is the largest recurring labelwise disagreement against the ordinary register. In particular none of the smaller periodic phase gaps can support such a nondyadic sharp lobe. The wrapped grid here is a comparison read of the same mass phase, not the concatenated register itself. No prime estimate is asserted.
