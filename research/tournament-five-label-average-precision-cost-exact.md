# Exact average cost for five-label mixed-precision seam trees

[Eight worst-case reads](https://github.com/eliottcassidy2000/math/blob/221f691393e591fd4a8600339b19f80659daf5d6/research/tournament_mod4_adaptive_one_exact_full_reconstruction_eight.md) are optimal with at most one exact read; [the same lower bound](https://github.com/eliottcassidy2000/math/commit/d6694d595072f94c474d6efc7c18d77fa4287cfb) holds even with unlimited exact sums. Worst-case equality conceals an average separation. For the uniform prior on all 1,024 labeled boards, and unit cost for each query, the exact optima are:

| Permitted precision strategy | Total depth over 1,024 words | Mean | Least maximum depth at this mean |
|---|---:|---:|---:|
| Mod 4; exact only at a genuine residual converse pair | 5892 | 1473/256 | 8 |
| Mod 4; at most one exact anywhere | 5796 | 1449/256 | 8 |
| Unlimited exact sums | 5684 | 1421/256 | 8 |

The restricted strategy uses the extra exact read on exactly the 32 words in collision pairs. Removing that last query gives optimal mean 1465/256 to find the **mod-four report class only**, counting each initial board equally (classes of size two get twice the weight). Conversely any tree identifying that class extends by one exact read on those 32 words. So allowing one early exact sum makes it cheaper on average to recover the complete labeled tournament than it is to recover just the residue class using only modular reads. Early precision saves 3/32 of a query relative to saving the exact read for the last ambiguous pair. Unlimited exact precision improves the mean again without improving the worst-case optimum.

## Exact decision-tree calculation

Encode the fifteen seams by their four coordinate indices among the ten arc-flip bits. A state consists of the set C of still-possible boards, the remaining exact allowance, and a depth bound d. A residue answer partitions C into at most four nonempty parts; an integer answer into at most five. Repeated constant queries can be removed. A mod-four answer already read is automatically constant on C, so there is no further query-history state to store; an exact upgrade can still be useful after a constant residue.

For each legal nonconstant partition {C_i} minimize |C|+sum T(C_i) where T is the optimal total remaining depth, with a tie broken first in favor of smaller maximum remaining depth. Terminal singleton cost is zero. A two-word state has cost two if the reports separate or the allowance can break the pair, and is impossible otherwise. In a no-exact state containing a genuine full-report collision, memoize impossibility. At the root one seam for each precision suffices by permuting the five labels in the signless arc-coordinate model. Subsequent choices enumerate all seams.

Depth 16 covers every possible nonredundant one-exact tree (15 residue addresses plus one upgrade); 15 covers an all-exact tree. The depth pruning uses that d levels with at most one exact response on each path can have no more than 5·4^(d−1) leaves. For total-depth pruning we relax all further queries to pure 5-ary or 4-ary, as appropriate. If b^e≤n<b^(e+1), the minimum external path length of an unrestricted b-ary tree with n equal-weight leaves is n(e+1)−floor((b^(e+1)−n)/(b−1)), the all-unit-weight Huffman bound (allowing dummy zero-weight leaves). This is only a lower bound for the actual read alphabet. Full exact sums dominate their residue at the same site when there's no allowance limit, so the unlimited calculation may omit residue queries. None of these prunings assumes any regularity of the candidate splits.

[Executable exact replay](https://github.com/eliottcassidy2000/math/blob/ab161c1ed3a3e558bcdf310dcffe324bf67f6a57/04-computation/tournament-five-label-exact-average-mixed-precision.js) gives the three totals. The first two cases also give the same optima under depth 8. This is average cost under a stated finite prior and noiseless reads, not an asymptotic tournament claim or a robust precision guarantee.
