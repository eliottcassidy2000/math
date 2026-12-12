# Exact sections of SAT witness projections, and why the section problem is hard

2026-12-12. [Gauss's filled-cell witness projection](https://github.com/eliottcassidy2000/math/commit/c547d63e66415bdee86c82a02aa00a660595c00a) is a simple-homotopy equivalence. Its pointwise section condition is strictly stronger and has an exact vertex test.

For a CNF without tautological clauses, let \(Y\) be its cubical satisfying-assignment complex and \(X\) the filled product witness complex. For a satisfying vertex \(v\), call a true literal **stable at \(v\)** if flipping its variable at \(v\) gives an unsatisfying assignment. Then \(X\to Y\) has a continuous section **if and only if every clause has a stable true literal at every satisfying vertex**.

Necessity: approaching \(v\) through the relative interior of any incident edge forces a section's witness for each clause to lie in the closed simplex of literals true at both endpoints. At \(v\) its support must lie in their intersection and in the set of true literals at \(v\). A literal belongs to that intersection exactly when it is stable. In particular all incident closed cells can have contractible preimages and this intersection can still be empty.

Sufficiency: at each satisfying vertex choose one stable true literal for each clause. On any cube, a literal chosen at one of its vertices is true throughout that cube. A free variable of the cube would have a legal flip at that vertex, so a stable literal cannot use such a variable. Interpolate the chosen witness vertices by the ordinary multilinear weights in the coordinates of the cube. This stays inside each clause's permitted simplex and agrees on shared faces. It gives a continuous section. Interpolating linearly toward it in each convex fiber then gives a strong deformation retraction over the base.

## Complexity from the succinct formula

The absence of a section has a polynomial certificate: a satisfying assignment and one clause for which every true literal can be switched off by a satisfying one-bit flip. Thus existence of a section is in coNP.

It is coNP-hard even for always-satisfiable 3-CNF input formulas. Reduce from [3-SAT](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf#page=15). Given a non-tautological 3-CNF \(\phi\), use fresh \(z,x,y\). For each three-literal clause \((a\vee b\vee c)\) introduce a fresh \(w\) and replace the clause by
\[
 (\neg z\vee a\vee w),\qquad (\neg w\vee b\vee c),\qquad (z\vee\neg w).
\]
For a shorter clause use \(\neg z\) as a guard directly. Append \((\neg z\vee x\vee y)\). The \(z=0\) branch is nonempty and forces every \(w=0\). If \(\phi\) is unsatisfiable then this is the whole satisfying complex: \(z\) and the \(w\)'s are locked, and every clause has a locked true literal, respectively \(\neg z\) or \(\neg w\). A section exists. If \(\phi\) is satisfiable, choose a compatible assignment with \(z=1,x=y=1\). The final clause has two true literals, \(x,y\), and both can be switched off separately, so a section does not exist. Thus deciding existence of a section is coNP-complete even under the promise of satisfiability.

Already the width-four version without private \(w\)'s makes the satisfying cubical base collapsible: use \((\neg z\vee C)\) for each original clause. Every cube of the \(z=1\) slice has a full prism down to the \(z=0\) cube, since turning the guard off never loses a solution. Collapse these prisms top-down onto the \(z=0\) cube. The same no-section reduction applies. Hence even a collapsible base and simple-homotopy equivalence do not reduce the local marked-witness section test to a trivial one. This is a complexity result about the succinct formula, not the enumerated complex or a proof of P versus NP.
