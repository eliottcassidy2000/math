# Exact nonadaptive apex distance when the old scores are known

December 10, 2026. The [triangle-only result without scores](tournament_cyclic_triples_optimal_multi_apex_without_scores_20261210.md) and [the concurrent error-correcting calculation for that observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796913158015679) use ordinary two-word minimum distance: a transitive deck can hide an adjacent swap. Adding the exact **old labeled scores** removes all linear-node ambiguity. For triangle readout the correct universal metric then becomes the span of **three** contact words. This differs also from [the nonadaptive numerical column result](chan_pak_nonadaptive_apex_three_set_cap_lower_20261210.md), which observes only the sums \(Ax\), not the individual apex triangles.

## Statement and observation model

A bank of \(m\) apices is fixed before seeing the tournament on \(n\ge3\) labeled vertices. Vertex \(v\) has its binary contact word \(c_v\) of length \(m\). For every apex and every original pair, the added reading is the labeled bit that their triangle is cyclic. The old cyclic triangles and labeled scores are exact. No Gram matrix is used.

Write \(g(a,b,c)\) for the number of coordinates not constant on the three words and \(g_*=\min_{i,j,k\text{ distinct}}g(c_i,c_j,c_k)\), counting labels even if words coincide. Over all pairs of distinct tournaments having identical old readings, the **minimum Hamming distance between their added readings** is
\[
 d_{\mathrm{bit}}=2g_* .
\]
If each whole apex report is considered one letter, the exact corresponding minimum distance is \(d_{\mathrm{apex}}=g_*\). These formulas include zero distances (collisions) and are worst-case over old decks.

Thus \(b\) false individual triangle bits and \(r\) erased individual bits can be corrected universally exactly when \(2g_*>2b+r\). If \(e\) full reports are false and \(u\) full reports erased, the condition is instead \(g_*>2e+u\). These are separate error models; neither statement assumes faults are random.

## Why a cyclic triple certifies the worst case

As in [the adaptive score-aware apex theorem](tournament_apex_reconstruction_without_old_gram_20261210.md), the common strong-module tree and quotient types are fixed by the old cyclic deck. Scores recover the order at every linear quotient: internal child-score averages strictly decrease down its order. At a prime quotient the only remaining possibility is reversal of the entire quotient, and then \(Bw=0\), where \(w\) gives the child sizes. Any two different completions therefore differ at a prime quotient with at least three children. Pick one original vertex from each of three distinct children there. Every cross-child edge at this quotient is reversed. For every apex coordinate nonconstant on the three chosen contact words, exactly two of the selected pairs have opposite contacts. Each of those two cyclicity bits toggles when its old arc reverses. This gives at least \(g_*\) report disagreements and \(2g_*\) individual bit disagreements in the full readout. Other changed nodes cannot undo a toggled bit: an old pair is compared only at its least common module.

For equality choose three labels attaining \(g_*\), give them the cyclic triangle, and let them form a module with fixed uniform contacts to the outside (for example put them before everyone else in an ordinal sum). Reverse the cyclic triangle. Old labeled scores remain unchanged; the same one internal triple is cyclic, and all external triple bits remain unchanged. Only the three inside pairs change, and at each nonconstant contact coordinate exactly two of those added bits change. This proves both exact minima. For \(n\le2\), the old scores already determine the tournament.

For a *given* old score-and-triple fiber there is also an exact formula: minimize over hidden nodes \(v\) the sum of \(d_H(c_i,c_j)\) over pairs separated into distinct children of \(v\). For reports, minimize instead the number of coordinates nonconstant anywhere on \(v\). A reversal at one hidden quotient is a legal change on its own; several changed quotients toggle disjoint old-pair bits, and for whole reports their changed-coordinate sets are unioned. If no node is hidden, the old observations already decode the tournament.

## Small fault budgets and the first redundancy jump

Three words have \(g\le s\) exactly if all three lie in a coordinate face of dimension at most \(s\). Thus the rule \(g_*\ge s+1\) says each \(s\)-dimensional face contains at most two vertices' words, including multiplicity. For \(s=0,1,2\), the exact capacities at length \(m\ge s\) are
\[
 2^{m+1},\qquad 2^m,\qquad 2^{m-1},
\]
respectively. The upper bounds follow by partitioning the cube into parallel faces of the indicated dimension. The constructions are two copies of every word, one copy of every word, and the even-parity code, respectively. It follows that for \(n\ge3\):

| Faults | Minimum fixed apex count |
|---|---:|
| None | \(\lceil\log_2(n/2)\rceil\) |
| One false individual triangle bit | \(\lceil\log_2 n\rceil\) |
| Two false individual triangle bits, or one false full report | \(1+\lceil\log_2 n\rceil\) |

For **three or four** false individual bits the answer becomes
\[
 \log_2 n+\log_2\log_2 n+O(1).
\]
Both budgets require \(g_*\ge4\), so every Hamming ball of radius one in the contact cube contains at most two words (otherwise take the union of the at most three flipped coordinates from its center). Double-counting gives \(n(m+1)\le2^{m+1}\). Conversely choose a parity-check matrix with \(m\) distinct nonzero binary columns in \(\lceil\log_2(m+1)\rceil\) rows. Its kernel has size at least \(2^{m-\lceil\log_2(m+1)\rceil}\) and pair distance at least three. For any three binary words their three pair distances sum to \(2g\), so pair distance three gives \(g\ge5\), enough even for four false bits. These asymptotics concern only the length; no asymptotically exact additive constant is claimed.

An independent finite check expanded the readings for all labeled tournaments on four or five vertices for several fixed banks. At \(n=5\), the contact-word rows coded as integers \((0,1,1,2,3),(0,0,0,2,3),(0,1,2,3,4),(0,0,1,1,2)\) gave exact minimum individual distances \(2,0,4,2\), respectively. At \(n=4\) the three-bit even-parity bank \((0,3,5,6)\) gave distance \(6\). The check groups tournaments first by the complete old labeled scores and cyclic bits, then compares all raw added words within each group.

Archive comparisons: [Syracuse cylinder information](https://github.com/eliottcassidy2000/math/commit/5ab42c931f0cf9143efe5969f98dc809d1bd09c3) warns against substituting a compressed statistic for the full register; here aggregating bits into \(Ax\) really changes the order of the required bank. [The runner plateau decorrelation](https://github.com/eliottcassidy2000/math/commit/022ad9c714b529f3215f53e3b0e8aa4823bc03ca) computes the exact support of one correction; here only cross-contact old pairs toggle, exactly two on a nonconstant triple. [The reciprocal eigenlattice](https://github.com/eliottcassidy2000/math/commit/3e0c36b4bd6a9459a668afcf812c9194c405454a) distinguishes quotient data from its lifted gluing: in the readout the parity constraint is likewise real information, giving exactly two permitted words per two-face instead of four. No implication for the planar Jacobian conjecture is asserted.
