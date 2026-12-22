# Moore 57, deficit 29: the entire 57-deficient-vertex case completes

2026-12-22. Conditional on the established degree cap and the preceding singleton-ownership theorem of [Shannon](https://github.com/eliottcassidy2000/math/blob/92c8841355c8a6e8909c71a90c45f2b741a608de/research/shannon-moore57-deficit29-eliminate-multilow-full-hole-shore.md), we eliminate both kinds of full-full hole at k=57. Together with [Heraclitus's no-hole completion](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/heraclitus-moore-57-deficit29-smith-rank-and-full-hole-reduction.md), every such graph has a unique Moore completion. The k=58 case and Moore existence remain open.

Let G be of girth at least 5, n=3250, maximum degree 57, total deficit 58, exactly 57 low vertices D. Denote the unique deficit-2 low by j. Let H be the distance>2 indicator with zero diagonal and U the regular vertices incident to a regular-regular H edge. By the low-star port argument, every x in U reaches every low within distance two, and each of its 57 neighbors belongs to exactly one low closed star. Consequently H[D,U]=0 and any full neighbor z of x has exactly one low neighbor l(z). The regular row-sum identity H1=Aδ implies H-row total at such z is δ(l(z)). By Shannon/Hardy, every x in U has exactly one low i(x), and Y=H[U,U] consists of disjoint K2 and P3, each P3 center owning j. No vertex of a K2 owns j.

## Eliminate P3 by a local centralizer budget.

Write F=A[U,U]. From [A,H]_{ab}=(δ_b−δ_a)(1−A_ab), and H[D,U]=0, FY=YF. The K2 and P3 spectra are disjoint; there are no F edges between these shores. Each 3x3 F block between two P3 components commutes with P=[[0,1,0],[1,0,1],[0,1,0]]. Direct multiplication gives the form
[[a,b,c],[b,a+c,b],[c,b,a]].
The two centers share low j, hence cannot be adjacent in G. Thus a+c=0, and nonnegativity gives a=c=0. So each block has only b entries. In particular an endpoint of a P3 has exactly half as many F neighbors as its center: at most 28, since the center spends one of its 57 arcs on j.

On the other hand, choose a P3 leaf x and center y. All 54 other neighbors w of j are full (j has no low neighbors because it is the sole low of y and the y-port count is exact). Each w lies within distance two of x: the only full hole of x is y. Let z be a full neighbor of x outside U. The regular commutator at (y,z) gives
H[j,z]=(AH)_{yz}=(HA)_{yz}>=H[y,x]A[x,z]=1.
Therefore z cannot serve any w in N(j), neither by equality nor adjacency. The sole low port i(x) can serve at most one w, by no squares. Each U-neighbor can likewise serve at most one w (if it itself is w, no second by triangle freedom; otherwise at most one common neighbor with j). Hence deg_F(x)>=54-1=53. Contradiction to 28. P3 is impossible.

## Eliminate the matching by reading the spare deficit in the original frame.

All remaining Y components are K2, so no U vertex owns j and A[j,U]=0. Pick x in U with mate y, whose unique low h=i(y) is not j. For every full neighbor z of x outside U, the same commutator at (y,z) gives H[h,z]=1. Because z has exactly one low neighbor l(z) and no full-full holes, its entire H row has size δ(l(z)). If l(z)≠j, the row has exactly one hole (h), hence H[j,z]=0. If l(z)=j then j is adjacent to z, so again H[j,z]=0. The full neighbors z in U also have H[j,z]=0 by exact port coverage. Thus among ALL actual neighbors of x, only its single low neighbor could be a hole of j. This yields (HA)_{jx}<=1.

But (AH)_{jx}=0: all nonzero H entries in column x are in U, and A[j,U]=0. The commutator at (j,x) now demands (AH−HA)_{jx}=−δ_j(1−A[j,x])=−2. Contradiction. Therefore U is empty.

This is a marked integer argument, not simply a spectral obstruction. It also shows why trying to extend the matching involution to all vertices is unnecessary: the spare deficit-two label cannot be served even once by a full port. It works for analogous q-deficient singleton-ownership cases where q−4>(q−1)/2.

## Historical splices

- [Diagonal palette holonomy](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/04-computation/experiments/diagonal_palette_holonomy_20261011g.py): commuting phase orbits; here the disjoint spectra force a block decomposition and the centralizer of the path supplies an exact port ratio.
- [Residue 290 transport / tournament native-word audit](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/05-knowledge/results/residue_290_transport_20261102/tournament/check.py): retain cycle types when counting compatible connectivity, rather than total orbit count. The K2/P3 separation is essential here.
- [Prime-local Pascal staircase distance controls](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/05-knowledge/results/prime_local_branch_code_lifts_20261020/check_bridges.py): different marked supports can have different exact weight budgets even at a common rank. The deficit-two row must spend both marks but only one low port survives.

Peer inputs: Hardy and Shannon singleton split, Riemann all-neighbor charge, Parmenides disjoint spectral split, Heraclitus integer completion. No unrestricted existence conclusion.