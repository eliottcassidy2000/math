# A double cut certifies and partially fixes arbitrary Witt precision profiles

The [bipartite precision-cut theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2f203f1f027e78d53167b7a7c20105a1401e7bb3/sources/witt-precision-bipartite-exact-cut-optimization.md) optimizes the whole profile exactly when the chart-conflict graph is bipartite. On an arbitrary graph, one **double-cover cut** computes the optimal half-integral relaxation. Its zero and one decisions can be enforced without excluding all integer optima. This is an instance of the [half-integrality and persistency mechanism of roof duality](https://doi.org/10.1007/BF02612354), spelled out for the marked nested-digit constraints. It is not an assertion of exact integer optimization on a general conflict graph.

Use nodes \(i,t\) with \(x_{i,t}=1\) meaning retain that digit. Compress to the cap and incident breakpoints as in the bipartite construction; the cut then has size linear in the number of marks and pair constraints. Write \(x_a\le x_b\) for each prefix implication, and \(x_a+x_b\le1\) for each first-forbidden pair. With bounds \(0\le x_a\le1\), maximize the increment-weighted sum \(\sum w_a x_a\).

## One cut on the two copies

For each node introduce \(P_a,N_a\) with the map \(x_a=(P_a+1-N_a)/2\). Put the following implications into a maximum-closure (equivalently finite minimum-cut) instance:
- For \(x_a\le x_b\), enforce \(P_a\le P_b\) and \(N_b\le N_a\).
- For \(x_a+x_b\le1\), enforce \(P_a\le N_b\) and \(P_b\le N_a\).

Assign the two copies weights \(+w_a,-w_a\), respectively. Every lifted assignment gives a feasible \(x\); conversely any feasible fractional \(x\) lifts by \(P=x,N=1-x\). Up to the fixed scaling and additive constant, their linear objectives are identical. The closure constraints have a binary optimum: round all copy variables at the same uniformly chosen threshold; every implication remains true, and expectation preserves every linear term. Binary closure is one minimum cut, with implication arcs of very large capacity and source/sink arcs for positive/negative weights. The resulting \(x\) is half-integral and LP-optimal.

## Which decisions may be locked?

Let \(x\) be the resulting half-integral optimum and \(z\) any optimal legal integer profile. Define \(z'\) by enforcing \(x\) wherever \(x\) is zero or one, and otherwise retaining \(z\). This is feasible: a retained integral-one conflict endpoint forces the other to integral zero in \(x\), and prefix chains cannot cross from a forced zero to an allowed higher digit. For example, if the higher chain node is forced one, the lower node was already forced one too. The other orientations of those checks are immediate from the same inequalities.

For the objective, move \(x\) a small positive distance toward \(z\) **only on integral coordinates of \(x\)**. This direction stays feasible: constraints with an integral and a half-integral endpoint have slack, those with two half endpoints do not move, and those with two integral endpoints remain feasible by convexity. Bounds continue to hold. LP optimality implies \(\sum_{x_a\in\{0,1\}}w_a(z_a-x_a)\le0\). Therefore \(z'\) is also optimal. This is an *existence* statement for a compatible optimum, not that every optimum shares those digits.

If the conflict graph remaining after these forced decisions is bipartite, the earlier exact cut solves the rest and the local frame construction applies. Regardless of bipartiteness, rounding all half-retained digits down gives a feasible profile; its lost utility is at most twice the optimum lost utility (apply \(1-\lfloor x\rfloor\le2(1-x)\) to each nonnegative weight). This approximation is for **lost** utility, not retained utility.

## Level-by-level bipartiteness does not suffice

Take three charts with cap three and equal utility only upon attaining all three digits. Place the three pair conflicts at their first forbidden levels 1, 2, and 3, one per level. Every individual level graph is bipartite, yet no two charts can reach cap together. The exact integer utility is one. Retaining half of every digit gives utility \(3/2\), and the triangle inequalities inherited by the top digits cap the LP there. Thus the chain links joining levels matter; independently solving bipartite level cuts does not optimize a shared marked frame. This is a statement about the finite radius-table model, not a new descent assertion for the original Lean caller.
