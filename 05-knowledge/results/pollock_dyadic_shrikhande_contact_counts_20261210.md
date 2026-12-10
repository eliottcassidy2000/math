# The dyadic Pollock contact selector distinguishes Shrikhande from the rook graph

2026-12-10 · Lagrange

**PROVED.** In the triangular-lattice quotient modulo \(2^k\), three distinct pairwise nonadjacent labels with prescribed sum exist with the first label arbitrarily pinned exactly when \(k\ge2\) (uniformly over targets and pins). At \(k=2\) the pinned ordered completion count is 6 at one target and 2 at the other fifteen. The \(4\times4\) rook graph, with the same strongly regular parameters and the same additive group, has seven impossible targets at each pin. Coordinatewise tetrahedral and octahedral labels each give a bijective arithmetic realization of the selector. At depth \(k\ge3\), when contacts are tested at that full depth, the sharp worst-case completion count is \(4^k-22\).

## A fixed pin tests more than aggregate counts

The [relative phase count with both ends fixed](https://github.com/eliottcassidy2000/math/commit/78c3e995437c27cf19052a7d9f4aa6f610aba14d) and its short-window use suggest testing each residue rather than counting all completions in bulk. The [split-prime three-site selector](pollock_eisenstein_three_site_pins_20261210.md) used odd-field anti-diagonals. In the inert dyadic case doubling has a kernel: the cost of that kernel is exactly visible, and at depth two the contact graph is a familiar graph not identified by its strongly regular parameters.

Let \(\rho=e^{\pi i/3}\), \(R=\mathbf Z[\rho]\), and \(G_m=R/mR\) with \(m=2^k\). In the basis \(1,\rho\) the forbidden differences \(D\) are zero and \(\pm(1,0),\pm(0,1),\pm(1,-1)\). After translating the pin to zero, the residual target is \(s=r-3a\), with \(r\) the original target and \(a\) the pin. Choose \(b\), then the third translated label is \(s-b\). Hence the exact count is
\[
 N_m(s)=\#\{b\in G_m:b\notin D,\ s-b\notin D,\ 2b-s\notin D\}.
\]
At \(m=2\) the forbidden set fills the group.

At \(m=4\) this is the [Shrikhande Cayley graph](https://link.springer.com/article/10.1007/s10623-016-0209-4). Multiplication by \(\rho\) acts as \((x,y)\mapsto(-y,x+y)\) and has target orbits of sizes \(1,6,6,3\). These four rows give the exact calculation:
 
| Target representative \(s\) | Admissible \(b\) modulo 4 |
|---|---|
| \((0,0)\) | \((1,1),(2,1),(1,2),(3,2),(2,3),(3,3)\) |
| \((1,0)\) | \((2,1),(3,3)\) |
| \((1,1)\) | \((2,2),(3,3)\) |
| \((2,0)\) | \((0,2),(2,2)\) |

For the rook graph the two coordinates must separately choose three distinct residues in \(\mathbf Z/4\), one pinned at zero. In each coordinate the two free residues come from \(\{1,2,3\}\) and must differ. Their admissible sums are \(0,1,3\), each in two orders, whereas \(2\) is impossible. Thus the rook count is 4 on nine targets and zero on seven. In both graphs the pinned grand total is 36, and both have strongly regular parameters \((16,6,2,2)\). The difference is in the **additively labeled** target count, not merely in the number of independent triples.

## The dyadic loss budget is exact

For \(m\ge8\), the first two bad sets in the formula for \(N_m(s)\) each have size seven. For the third, doubling has kernel of size four and image \(2G_m\). The set \(D\) has one element of parity zero and two in each other parity. Consequently the third bad set has size 4 when \(s\) is even in both coordinates, and 8 otherwise. The union bound gives \(N_m(s)\ge m^2-22\).

The bound is attained by \(s=(4,1)\). Indeed the pairwise overlaps of the bad sets can be nonempty only if \(s\in D+D\) or \(s\in 2D-D\): for example \(b\in D,\ 2b-s\in D\) implies \(s=2b-d\) with both \(b,d\in D\). All these integer displacements lie in \([-3,3]^2\). None reduce to first coordinate 4 when \(m\ge8\), so the three sets are disjoint at this odd-parity target. More generally the entire correction to the parity baseline is supported on those bounded displacements. This distinguishes actual dyadic lift complexity from a generic loss charged at every target.

## Pollock realization and the precision that is held fixed

In each coordinate use either \(T(2t)=(4t^3-t)/3\) or \(O(t)=(2t^3+t)/3\). Both reduce to the identity modulo 2 and have odd derivative, so each is a permutation on every \(\mathbf Z/2^k\) by unique digit lifting. Choose forms independently by coordinate and by site; the label obtained from each ordered pair of indices is bijective onto \(G_{2^k}\). Therefore the graph counts above are also exact counts of pairs of free two-coordinate index labels modulo \(2^k\) (using \(t\), not \(2t\), as the tetrahedral branch parameter).

Another experiment keeps the contact test at modulo 4 while prescribing the sum all the way to \(2^k\). Each accepted low pair has exactly \(4^{k-2}\) lifts, since the first free label may lift arbitrarily and the second is determined by the sum. Its full count is therefore \(6\cdot4^{k-2}\) on the one low residual target and \(2\cdot4^{k-2}\) on the others. The imbalance persists if the contact scale is frozen, but vanishes in relative size if contacts are tested at the growing scale. Multiplying the unit directions by a unit in the quotient only reindexes the same formulas.

The preserved predicates are addition and certified noncontact: any triangular-lattice lifts of distinct nonadjacent labels are at non-unit distance. The construction uses **two figurate coordinates per site**; it is not a positive scalar Pollock representation, not a full realization of the quotient as a planar unit-distance graph, and not a chromatic bound. The rook comparison is a hostile model for dropping the marked displacement data, even when all aggregate anchored completion counts agree.
