# A recursive subtree whose certificates really do terminate

The density-one statement for single links in [the main note](README.md) does not prove closure of its child set. Reverse the construction instead: start with an already accepted root and choose only parents that both descend to it and can be reused to choose their own parents. This gives an explicit infinite recursive family, without imputing that property to an arbitrary seed.

For any odd child \(m\) with \(3\nmid m\), fix an odd-run length k and a permissible \(\ell_0\) from the congruence in the main note. The parents with even-run length \(\ell_0+jP\), \(P=2\cdot3^{k-1}\), satisfy
\[
 n_j=2^k\frac{2^{\ell_0+jP}m+1}{3^k}-1.
\]
By the order calculation, \(v_3(2^P-1)=k\). Therefore the quotient in this formula changes modulo 3 by a fixed nonzero increment as j increases by one: expand \((1+3^kc)^j\) modulo \(3^{k+1}\). Exactly two out of every three j-classes produce fertile parents \(3\nmid n_j\). Large choices strictly descend in one packet. This is an exact second digit after the endpoint match, invisible to the first mod-\(3^k\) test.

For a simple bounded-growth subtree take k=1. If \(m\equiv1\bmod3\), try \(\ell=1,3,5\); if \(m\equiv2\bmod3\), try \(2,4,6\). Exactly two of each triple are fertile. For \(m>1\) all are strictly above their child, and have
\[
 n=\frac{2^{\ell+1}m-1}{3}.
\]
Start from 85, which has a single packet to 1, so the entire recursive family stays above the small-size cutoff except at the terminal. Distinct children have disjoint sets of chosen parents, since the packet map is deterministic. All levels are disjoint, since the first landing at 85 decides the level and all moves strictly decrease. The analogues of the two mirror ports do not need a hypothetical descent outside the constructed subtree.

In particular there are at least \(\gg X^{\log_{43}2}\) members of this specified family of size at most X: both parents are strictly below \(43m\). A slightly better estimate separates the two costs. The smaller chosen parent is strictly below \((32/3)m\), and the larger below \((128/3)m\), independent of type. Thus the subtree has \(\gg X^\delta\) members up to X, where \((32/3)^{-\delta}+(128/3)^{-\delta}=1\). To see this, weight a branch by the corresponding reciprocal cost to power δ; the two weights sum to one. Stop when the products of the upper costs first exceed \(X/(85\cdot128/3)\). Every leaf then has size at most X and weight less than \((85\cdot128/3)^\delta/X^\delta\); their weights sum to one. This is a result for the deliberately restricted reusable tape forest, not a claim about the best known Collatz inverse-tree count.

Every node stores only checkpoint 1 with the triangle. Its strong apex reader from [the companion](CHANPAK_READER.md) has the exact total \(18\cdot2^{n-4}-7\). Each certified arithmetic edge can be accompanied by deletion of the reader, the fixed-count handoff, and insertion of the next reader. This produces an infinite family of **actual** Chan–Pak totals with an explicit descending tournament program. The total family is sparse because replacing a long unary size by a path count exponentiates it. No claim is made that every natural seed can be placed into this particular subtree, or that it contains every sufficiently large admissible odd total.
