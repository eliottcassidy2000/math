# The odd-clock binary rank stabilizes after its first drop

2026-12-11. In the [Smith and singular law](kaczynski_odd_sliding_clock_smith_singular_projection_20261211.md), write \(a=(m-3)(m-2)!!/6\) and \(r=(m-1)(m-2)!!/2\). Over \(\mathbb F_2\), the full matching transfer satisfies the exact law
\[
 \operatorname{rank} A=r,\qquad \operatorname{rank} A^t=r-a\quad(t\ge2).
\]
At zero there are precisely \(a\) Jordan blocks of size two, \(m!!-r-a\) of size one, and none larger. This describes the binary extension at zero, not the nonzero dynamics or the \(2\)-adic valuations of the nonzero eigenvalues.

Write \(M_i\) for the paired-sum readout at physical slot \(i\) (disallow the singleton at \(i\)). For two distinct active slots \(i,j\), write \(W_{ij}:M_j\to M_i\) for the overlap matrix. Over \(\mathbb F_2\), \(W_{ji}=W_{ij}^{\mathsf T}\). The two-slot calculation shows that \(\ker W_{ji}\) in \(M_i\) has one basis vector on every six-state orbit of \(\{i,j,*\}\): the sum of the three paired-sum coordinates belonging to that orbit. The three-state blocks contribute no kernel.

After conjugating away rotation, the ranks of the first three powers of \(A\) are those of the paired-sum identity, one overlap, and \(W_{ji}W_{ik}\), respectively, for three distinct consecutive physical slots \(k,i,j\). This follows from the disjoint injective inclusions of paired sums and the surjective readings of their coefficients at the two ends. It is enough to show that the pairing between \(\ker W_{ji}\) and \(\ker W_{ki}\) in \(M_i\) is nondegenerate: then \(\ker W_{ji}\) has zero intersection with \(\mathrm{im}\,W_{ik}=(\ker W_{ki})^\perp\), making the second overlap cost no additional rank.

## Four labels determine the full pairing

Decompose the matching space into orbits of permutations of \(\{k,i,j,*\}\), holding the external partners and all other pairs fixed. There are three types:

* **No internal pairs.** Four distinct external labels are connected to these four positions. A six-orbit on one side fixes the external partner of \(k\), and on the other side fixes the external partner of \(j\). There are four choices on each side. They are incompatible when equal, and otherwise two matching states share the pair of constraints. Those two states constitute exactly one \(M_i\)-coordinate: they exchange the partners of \(i\) and \(*\). The pairing block is \(J_4-I_4\), which is invertible over \(\mathbb F_2\) since \(J_4^2=0\) there.
* **One internal pair.** There are two external partners. For a kernel generator on the first side, the internal pair must touch \(k\), and all such configurations form one six-orbit. On the other side it must touch \(j\), again one six-orbit. Their intersection requires the internal pair \(k-j\), leaving \(i\) and \(*\) to exchange the two external partners. This is one \(M_i\)-coordinate, so the pairing block is \([1]\).
* **Two internal pairs.** Every three-subset contains an internal pair, so neither side has a kernel generator.

Thus all pairing blocks are invertible (including the empty one). The rank of \(A^3\) equals that of \(A^2\). Equality of ranks of consecutive powers gives equality of their images, hence equality of all subsequent ranks. If \(m=3\), there are exactly three distinct physical slots and the same proof uses only the two-internal-pair orbit. Finally \(\operatorname{rank}A-\operatorname{rank}A^2=a\) counts the size-two blocks, since no larger ones can remain. The distinction between stable mod-two rank and rational stable rank has therefore been traced to precisely the two-slot six-cycles, with an invertible four-label overlap preventing any further drop.
