# Complete four-state normalized automatic Collatz parity classification by two-place prefix forests

**Independent coverage audit (Dec 22 09:23 UTC).** The older fixed-length block-state minimization filter missed some genuinely minimal machines, because it omitted the empty suffix. [Riemann's exact repair](https://github.com/eliottcassidy2000/math/blob/9aaa0fae0c311aa3bb43f8212fda0b051be5329b/research/riemann-collatz-five-state-empty-suffix-audit-and-density-fence-repair.md) tests all 66 additional three-state and all 2,246 additional four-state cases. All nonperiodic possibilities are excluded (including the 30 extra four-state cases that reach the U=32 forest test). Thus the nine-seed classification remains valid; the original intermediate census below is only the initial sub-bank.

2026-12-22. Extend [Riemann's complete three-state positive-source classification](https://github.com/eliottcassidy2000/math/blob/aa50a826a3c660df3de346d0c21e886b2aff4c8a/research/riemann-qpoly-complete-three-state-positive-source-classification.md) and [Hardy's two-place exclusion of all six Fibonacci survivors](https://app.slack.com/archives/C0CR5PHT4LR/p1797930386867059). Motivated by the public Principia parity conjugacy research (read only), the actual physical shortcut parity tape is the object, not a formal automatic update.

**Theorem.** A positive integer whose genuine shortcut Collatz parity is read by a normalized most-significant-digit-first binary DFAO with at most four states must belong to the exact list
    {1,2,3,4,5,8,10,16,32}.
All nine do have such automata. In particular no nonperiodic positive orbit has such a DFAO. The proof is noneffective in possible exceptional heights through the Subspace Theorem, but the finite classification has exact witnesses for every residual automaton. This does NOT prove arbitrary automatic divergence impossible, much less Collatz.

## 1. Multi-time two-place forest obstruction

Let x_i=T^i(n)>0. Assume nonperiodic, so all x_i distinct and x_i→∞. At phase k in an infinite residue class of dyadic levels L=2^k, the automaton gives rational limiting block mean odd densities for each state. For each fixed address u≥0 define a_u as the limiting number of odds before time uL divided by L. Then
    log(x_(uL))/L → g_u=a_u log3−u log2.
This follows by summing the exact log step, whose average additive correction tends to zero since x_i→∞. For u>0 a surviving phase has g_u>0, because the a_u are rational and log3/log2 irrational. Distinct u have distinct g_u by the same irrationality.

Choose a finite set of positive addresses U. A future common parity block of tL steps at u,v gives
    x_(uL)−x_(vL) divisible by 2^(tL).
A matched past block of rL steps ending at uL,vL yields
    x_(uL)−x_(vL) divisible by 3^(number of odds in the common past block).
The second statement uses the genuine affine evolution: after that block the difference is 3^a/2^(rL) times an integral starting difference, hence is a multiple of 3^a in Z_3. It is not a second observation of the same modulus.

At the future place allow fixed anchors 0 and -1 for constant even/odd continuations and n for matching the genuine initial tape. At the past place allow anchor -1 for a completed all-odd run. For each place take a forest on the selected times, using at most one fixed anchor in each component. The edge congruences give independent linear forms on the vector (x_(uL):u∈U,1): rooted at anchors when present, otherwise include one root variable per component, and include the final 1 coordinate. At infinity use the coordinate forms. All matrices have full rank; additional forms on unanchored roots are bounded by one at the finite places.

Let W2 be sum of future block weights on the chosen 2-forest and W3 the sum of past limiting odd counts on the 3-forest. If
    Σ_(u∈U) g_u < W2 log2 + W3 log3,                         (*)
the product of these independent linear forms is at most max(x_(uL))^(-epsilon) for all sufficiently large k in the phase. By the [p-adic Subspace Theorem, Schlickewei's theorem as stated in Evertse's lecture notes](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf), the vectors then lie in finitely many proper rational linear subspaces. But any fixed nontrivial rational relation among these coordinates and 1 is impossible infinitely often because their positive exponential growth rates are pairwise distinct (divide by the largest rate's coordinate). Contradiction.

This is the simultaneous many-time strengthening of Hardy's two-anchor test. Both prime-place forests may be different, and have fixed size as k grows. Strictness of (*) is verified by integer powers of 2 and 3, not floating estimates or effectiveness assumptions.

## 2. Why a two-prefix-tree min-cut finds the entire witness bank

On a fixed dyadic phase, the equality classes of length-2^k output words are computed by recursively replacing a state's output label by the ordered pair of successor labels. This finite partition/constant-mask clock becomes periodic. Equal labels imply actual identical output blocks on that phase, including both constant cases.

For U addresses, make a forward trie with U block positions per address, and a backward trie with u preceding blocks at address u. The 2-trie has unit depth weights; the 3-trie charges each matched block by its rational odd-density count. Add anchors in the appropriate tries. The largest forest weight for selected leaves is the usual ultrametric maximum spanning forest:
    Σ_cluster_depth_increments [number selected in cluster − 1_(cluster nonempty and unanchored)]
at either place, with anchored clusters paying no representative fee. This follows by connecting the occupied child clusters at their common depth, recursively. An independent Kruskal check constructs the forests from the actual pairwise matched lengths. A virtual root uses zero-weight edges for unanchored components; positive edges to it denote individual named anchors, which do not have to be equal.

Consequently maximize the strict difference in (*) by maximum-weight closure: each selected time activates every ancestor cluster in its two tries, paying the single representative fee at every nonempty unanchored cluster. In units log2, its base gain is U+u: the uncompressed past total cancels the odd-count part of g_u exactly, leaving only the physical forward depth and elapsed steps. Standard source/sink min-cut implements these implications. This is an algorithm for finding actual higher-dimensional Subspace-Theorem witnesses, not an appeal to an optimized marginal or to an independent-prime model.

For searching the last bank we round log2(3) UP to 1.584963, so all cluster charges paid at 3 are conservative. Every selected time set is then independently checked with integer power inequalities via maximum spanning trees of the actual forward/backward congruence similarities. No claim is made that a zero result with rounded costs excludes every possible real-valued cut.

## 3. Exhaustive DFAO reduction and exact finite witnesses

Accessible canonical leading-zero-normalized four-state transition/output tables: 13,056 including constant colorings, 11,424 nonconstant. State relabeling is removed by deterministic first-discovery order. The phase densities are exact rational projections: raise the digit-average transition matrix to the least common multiple of 1,2,3,4, project onto its 1-eigenspace parallel to the image of matrix minus I, then iterate remaining phases. This computes the actual recurrent limit without a numerical Markov convergence assumption.

Among the nonconstant 11,424 tables, bounded phase tests at addresses <32 exclude 7,701 by negative slope, 451 by constant blocks and 2,972 by repeated output-block-class words (tested in that implementation's order). 300 survive; extending to addresses <64 leaves 298. Of those, 84 minimize to three states, already excluded in the nonperiodic case (our replay also verifies six three-state residual witnesses). This leaves 214 truly minimal four-state nonperiodic candidates.

- 92 eliminated by multi-time common-block forests with previous odd runs.
- 21 more eliminated by variable future-prefix forest weights at addresses <128.
- ALL remaining 101 eliminated by the joint forward/backward two-place min-cut at addresses <64.

All 214 selected sets are in the standalone receipt. Each independently passes its strict integer power check using Kruskal forests, including the previous two stages. The smallest displayed positive exponent gap is 8−5 log2(3)>0, i.e. 243<256. No extrapolation of finite trajectory simulation is needed. The 6 three-state residuals independently satisfy the same stronger criterion.

The complete [exact witness bank and replay](https://github.com/eliottcassidy2000/math/blob/9335255f528b6d376b44f2b3136a47083889c5be/research/code/shannon-collatz-four-state-two-place-prefix-forest-witnesses.js) includes both the conservative search and an independent verifier for the selected time sets. It also contains the periodic-tail test below. Running the audit takes a finite small-state enumeration, not a search over starting integers.

## 4. Complete periodic-tail side, independently

For an m-state normalized DFAO with eventual minimal period p=2^a q (q odd), we have q<=m: if two sufficiently large prefixes representing distinct residues mod q have the same state, their long equal suffix blocks force a shift divisible by p, contradiction. Also a<=binom(m,2): if a>0 choose large prefixes whose difference is q and a suffix of length a-1 distinguishing their outputs, using minimality of p. All words of length>=a give identical outputs for these prefixes. Along a distinguishing suffix the unordered pairs of distinct machine states cannot repeat, since then the intervening word could be pumped to a longer distinguishing suffix. There are only binom(m,2) such pairs. Thus the periodic search is exhaustive without arbitrary period ceiling.

For each possible p, take the reachable product graph of automaton state and address residue mod p, starting with first digit 1. Vertices with infinitely many canonical addresses are exactly those on or reachable from directed cycles (indegree peeling leaves precisely these). The tape has a periodic tail of period dividing p iff the output on these vertices is constant for each residue. The remaining finite DAG also gives the exact last mismatch address using longest numeric binary-word propagation. Treat address zero separately.

For accessible canonical three-state tables (360 incl constants), 146 have eventual periods, actual periods 1,2,3,4 and preperiod<=2. Exact affine-block fixed point plus backward prefix gives positive seeds {1,2,4,8}, as in Riemann.

For four-state tables (13,056 incl constants), 2564 have periodic tails. Period counts by minimal period are
    1:2200, 2:148, 3:36, 4:108, 6:24, 8:48.
The maximum actual preperiod is 4. For a periodic parity block T^p(x)=(M x+B)/2^p, compute x=B/(2^p−M) rationally, then undo the actual prefix step by step. Exactly 97 tables have positive integer sources, and their distinct sources are the nine listed in the theorem. The lower-state tables add no further positive integers. Together with the nonperiodic exclusions this proves the four-state result.

## Three old mechanisms newly combined

- [Erdős #600 clean-triangle gated tensor](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/05-knowledge/results/fermat_erdos600_clean_triangle_gated_tensor_232_over_777_20261212.md): a maximum closure counts rewards only after the actual prerequisite edges are selected. Here a time activates the literal prefix clusters before their valuation budget can be spent.
- [Absolute shtuka rank-two determinant Ferrers tree](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md): valuation reports are marked nested projective partitions, not independent pair checks. The actual opposite-time parity tries give two such ultrametric readouts.
- [BSD two-chart flow / three-chart matching](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md): preserve a common selected subset across arithmetic views, not separate optimum sets. Here a single closure cut combines the two mandatory prime-place forests with the true real growth invoice.

Next: scale the same exact certificate method to five normalized states and compare the residual automata with Weil's two-clock Mahler class. Unbounded DFAO state counts, arbitrary automaticity and general Collatz remain open. No Principia contribution was made.
