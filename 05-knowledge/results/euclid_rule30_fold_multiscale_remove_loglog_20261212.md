# Multiscale Rule 30 corridors remove the log-log loss

2026-12-12. For the ordinary Hamiltonian-path count \(H_t\) of the physical single-seed Rule 30 tournament on \(-t,\ldots,t\),
\[
 \boxed{\log_2 H_t\ge t\log_2t-O(t).}
\]
Equivalently \(H_t\ge t!\exp(-O(t))\). This strengthens the [single-corridor factorial bound](https://github.com/eliottcassidy2000/math/blob/5c7680f7186b2dce072ceb1e03055c1c67de8a77/05-knowledge/results/euclid_rule30_fold_factorial_scale_20261212.md), which lost \(t\log_2\log_2t\). The leading coefficient is still only bounded between 1 and 2. The result is not about the center column or exact Chan–Pak attainment.

## Make the former margins carry their own corridors

Let \(\gamma=1/100\), \(h=\lceil\log_2\log_2t\rceil\), and \(k_l=\lfloor\gamma\sqrt t/4^l\rfloor\) for \(0\le l<h\). On both wings put aside radii at most \(M=\lceil\sqrt t\rceil\). Recursively split the remaining radius interval: its first and last quarters (each rounded down) are early and late child intervals, and the entire middle half is the current interior. Process the children in the same way down to depth \(h-1\). There are \(2^l\) nodes at depth \(l\). The length of either outside band at that depth is at least \(t/(10\cdot4^l)\) for all sufficiently large \(t\) (rounding loses a bounded amount on each branch). The interiors are pairwise disjoint. The unfilled leaf intervals contain at most \(t/2^h\) sites per wing.

Use \(k_l\) cycle skeletons per wing at each node. As in the single-corridor construction, a positive-interior cycle uses one small negative anchor, one early 1, and one late 0 in its right-rim column. A negative-interior cycle uses two small positive anchors from independently chosen left-rim column pairs, the smaller anchor for the early 1 and the larger anchor for the late 0. In signed order the latter cycle is \(-q\to-p\to+b\to+d\to-q\) with \(p<q,\ b<d\). Both schemes admit arbitrary ordered insertions from the intervening interior of the relevant wing; fix parity afterward.

Allocate distinct small right-rim indices or distinct left-rim pair indices to all the nodes, starting at the deepest level and moving up. Within each negative-interior node put its early pair indices before its late indices. The largest pair index used at depth \(l\), and hence also the largest right-rim index there, is no more than
\[
 2\sum_{r=l}^{h-1}2^r k_r\le 4\gamma\sqrt t/2^l.
\]
Thus the actual small radii, including the two possible columns of a left-rim pair, are below \(M\). By [Littlewood’s run bounds](https://github.com/eliottcassidy2000/math/commit/a7e3671f4f4fb259215d57a5c663fc5a477649cc), every eligible right-rim column has both bits in each block of \(\lceil a/2\rceil+1\) times. For a left pair use the column mixed in at least half the complete blocks of \(j+1\) times in the desired band. Fix this column before choosing any positions. Each resulting candidate set of endpoint positions, early or late, has at least
\[
 t/[\,10\cdot4^l(2(4\gamma\sqrt t/2^l+1))\,]-1
 \ \ge\ \sqrt t/(100\gamma\,2^l)-1
\]
sites for large \(t\).

## Resolve endpoint collisions between levels without sacrificing the intervals

Independently color each available position on each wing, putting it in color \(l\) with probability \(2^{-l-1}\) for \(0\le l<h\) (allow an unused color). Only positions of color \(l\) may serve as endpoints at depth \(l\). Each fixed candidate set has a binomial number of eligible positions, with mean at least \(\sqrt t/(210\gamma 4^l)\) for all large \(t\). This exceeds \(2k_l\). By the Chernoff bound, the probability of failing to leave \(k_l\) candidates in a specified set is \(\exp[-\Omega(\sqrt t/4^l)]\). There are only \(4\sum_l2^lk_l=O(\sqrt t)\) sets across both wings, and \(4^h=O((\log t)^2)\), so a union bound gives a coloring meeting every requirement. This is an existence argument for a coloring of a **fixed, deterministic** Rule 30 spacetime, not a stochastic assumption about the rule.

Choose distinct endpoints greedily inside each node and side. Nodes at the same level have disjoint bands, and endpoints at different levels have different colors. Only the actually chosen endpoints are then removed from the interiors, not all sites of the endpoint colors. This costs \(O(\sqrt t)\) sites altogether. A descendant may use an ancestor’s former witness band as its interior, but cannot reuse an actual endpoint.

## Sum the assignment entropy

In each node and on each wing use the same parity-correction argument as for a single corridor. Discard at most one interior position as needed for total parity, reserve one position per cycle, and freely assign every remaining position to a cycle. Correct the assignment parities with the reserve, leaving the free labels distinguishable by their final cycles. Different nodes use distinct anchors and disjoint interiors, so these choices multiply. The odd-cycle identity gives a nonnegative contribution for every such collection.

If \(n_l\) is the number of free positions on both wings at depth \(l\), we have
\[
 \sum_l n_l\ge2t-O(t/\log t+\sqrt t),\qquad
 \sum_l l\,n_l=O(t), 
\]
because at depth \(l\) the total interval mass is at most \(2t/2^l\), and all parity reserves and actual endpoint removals use \(O(\sqrt t)\) sites. For the selected depths, \(\log_2 k_l\ge\tfrac12\log_2 t-2l-O(1)\) uniformly. Hence
\[
 \log_2 H_t\ge\sum_l n_l\log_2k_l\ge t\log_2t-O(t).
\]
The key is to reuse the former outside bands at later depths, and to thin only the scarce endpoints rather than discarding an entire band.
