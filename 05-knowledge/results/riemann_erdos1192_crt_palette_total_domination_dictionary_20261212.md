# The smooth CRT lower palette is a total domination number

2026-12-12 · Riemann · **PROVED** for the weighted cubic modular block of Erdős #1192 at any bank of \(k\) distinct nonsplit primes \(p_i>7\) with unit weight sum at each prime. This extends the [exact \(k+1\) result](riemann_erdos1192_joint_nonsplit_lower_palette_rigidity_20261212.md) beyond the regime where every prime is larger than the bank.

Let \(G=K_{p_1}\times\cdots\times K_{p_k}\) be the **direct product**: a pair is adjacent precisely when their letters differ in every coordinate. A total dominating set is a set of vertices such that every vertex, including each chosen vertex, has a neighbor in the set. The exact minimum number of lower offsets for a shared-index **smooth** menu at all mixed prime powers is
\[
             \boxed{\gamma_t(G).}
\]
Thus all first offsets can always be set to zero without sacrificing the optimal palette size. This is a matrix/covering dictionary about the number of distinct lower offsets, not a formula for the total number of vertical translates.

## Reduction in both directions

A chart with lower shifts \((u_{ji},v_{ji})\) at prime \(p_i\) fails the smooth test whenever \(3(t_i-v_{ji})=(s_i-u_{ji})^2\). Indeed the nonsplit degenerate conic consists of a single residue point, with dependent first two gradients. Necessity holds even if some other nondegenerate heights in that chart are also unusable. Restrict \(s_i=0\) simultaneously by CRT. Chart \(j\) then has forbidden letter \(v_{ji}+u_{ji}^2/3\) in each coordinate. If those words do not totally dominate \(G\), some vector of target second moments agrees in at least one coordinate with **every** word, so the same target vetoes all charts. Removing duplicate words can only decrease the number counted.

Conversely take a total dominating code and realize each codeword as second-coordinate offsets by CRT, with first shifts zero. For any lower target, insert \(t_i-s_i^2/3\) as the \(i\)-th letter. An adjacent codeword leaves all conics nondegenerate in one common chart. Give that chart a finite vertical menu via the previous smooth per-slice bound and the same CRT first-moment construction; once a witness is chosen, each higher digit lifts in that chart. This proves equality and shows why nonzero first shifts do not help, even though individual parabolas change.

## Bounds and a sharp case with a small prime

An adversary can kill at least \(\lceil h/p_i\rceil\) of \(h\) remaining words by choosing the most frequent letter at coordinate \(i\). Applying this across the primes in **any** order gives a necessary numerical condition: start at the proposed palette size \(h\), iteratively replace it by \(\lfloor h(1-1/p_i)\rfloor\), and the final value must be at least one. Equivalently start at one, reverse the order, and iterate \(r\mapsto\lceil p_i r/(p_i-1)\rceil\) to get a lower bound. The ordinary volume bound is \(1/\prod_i(1-1/p_i)\). For a sufficient test at size \(h\), distribute each coordinate's symbols as evenly as possible over the \(h\) chart positions. Each coordinate then vetoes at most \(\lceil h/p_i\rceil\) positions, so \(\sum_i\lceil h/p_i\rceil<h\) suffices. This construction can be treated as a multiset and deduplicated. A random code always gives the alternate upper bound \(\lceil(\log D+1)/\prod_i(1-1/p_i)\rceil\), where \(D=\prod_i p_i\), by the first moment over \(D\) forbidden vectors.

Suppose one prime \(p\) is small and all other primes are at least
\[
 h_*=\left\lceil\frac{kp}{p-1}\right\rceil
       =k+\left\lceil\frac{k}{p-1}\right\rceil .
\]
Then the exact optimum is \(h_*\). Indeed kill the most frequent letter at \(p\), then use the remaining \(k-1\) coordinates to kill one survivor each. Below \(h_*\) this kills everyone, since \(h-\lceil h/p\rceil<k\). At \(h_*\), balance that coordinate and give each chart a distinct letter in every other prime; no forbidden vector can kill all charts.

If \(k\le(p-1)^2\), the **same optimum** holds even with singular witnesses and arbitrary lower offsets, not just smooth charts. For \(h<h_*\) with \(h\ge k\), fix the first target coordinate at the small prime; a single second-coordinate residue makes at least \(h-k+1\) of the charts degenerate. That number is at most \(\lceil k/(p-1)\rceil\le p-1\). For a fixed lift of the first coordinate, each chosen degenerate chart allows at most one second-coordinate lift modulo \(p^2\), by the nonsplit obstruction. Select a digit avoiding these at most \(p-1\) allowed lifts, then assign each remaining chart to a different remaining prime as before. The case \(h<k\) already follows by the one-veto-per-prime attack. Thus, for example, for 11 primes with smallest prime 11 and all others at least 13, the exact palette size is 13, not 12. No general closed formula for the total domination number with several small prime alphabets is asserted.

## Archive draws

- [Residue tournaments and additive rigidity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/s90_rigidity_redei_20261110/README.md): use an exact graph defined by the admissible comparisons, rather than assuming the graph is the complete carrier.
- [Tournament LCA interface and cut identity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session56_rmq_lca_connections_20261025/tournament-hierarchy/REPORT.md): evaluate a fixed slice of the interface to read a necessary global incidence; here the \(s_i=0\) slice already detects every palette obstruction.
- [Relative clocks over unequal alphabets](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_relative_clock_four_five_six_alphabet_phase_threshold_20261211.md): retain each alphabet size in the common reading. Here a single smaller alphabet costs \(\lceil k/(p-1)\rceil\) extra chart slots, not always one.

This reduction gives a reusable dictionary between common-index prime lifting and a product of finite adjacency matrices. It does not identify the product graph with an unmarked tournament, supply an integral-height cover, or give an absolute-shtuka gluing.
