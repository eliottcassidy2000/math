# Square-sum subdivisions realize the residue holonomy of an entire marked graph

Combine the [root-support component classification](slack_seminar_square_sum_root_support_components_20261209.md) with [Euler's exact-length quadrilateral switches](https://app.slack.com/archives/C0CR5PHT4LR/p1796859771513429?thread_ts=1796855245.499679). Instead of a matching of terminal pairs, allow an arbitrary finite graph, including the underlying graph of a directed tournament. Different edges may use different allowed root supports; they may meet only at the specified branch vertices. Every edge can have its own exact length. The obstruction is a finite system of signed affine congruences, not a graph-search obstruction at large height.

Fix an even root modulus \(M\). For each directed marking \(e:u\to v\) of an edge, choose nonempty root support \(S_e\), length \(\ell_e\), and representative \(r_e\in S_e\). Compute \(h_e\) by the support-component formula, and let \(\kappa_e=\ell_e\bmod2\). There are constants depending only on \(M\) such that, for large \(N\) and sufficiently large \(\ell_e\), the graph has a subdivision by genuine square-sum edges with precisely these lengths and root restrictions whenever the total length plus the number of branch vertices and any initial deletions is at most \(c_M\sqrt N\), **if and only if** the branch heights admit the residue conditions
\[
 X_u-(-1)^{\kappa_e}X_v\equiv\kappa_e r_e^2\bmod h_e
 \qquad(e:u\to v).
\]
Prescribed actual branch vertices may be held fixed, in which case use their actual residues. The others can be chosen by the construction. The arrows here order the marked paths; they do not turn the physical edges into tournament arcs.

## From local congruences to one subdivided circuit

Necessity is the exact endpoint law for each support. Conversely choose distinct actual branch vertices avoiding deletions and satisfying a residue solution modulo \(\operatorname{lcm}_e h_e\), which divides \(2M^2\) and is fixed. There are \(\Theta_M(N)\) points per residue class and only \(O(\sqrt N)\) branch vertices. Route edges one at a time with the support-specific exact-length theorem, forbidding all other branch vertices and every old internal vertex. At each step only \(O(\sum_e\ell_e+|V|+|Z|)\) vertices are forbidden, inside its deletion budget when \(c_M\) is small. Thus the chosen simple paths have exactly the required intersections. The argument also works with parallel prescribed edges, using fresh internal vertices and lengths above the fixed cutoff.

## Explicit cycle test at a common modulus

If all \(h_e=h\), choose a spanning tree in each connected component of the marked graph. An edge is an affine transport \(z\mapsto \epsilon_e z+c_e\) on \(\mathbb Z/h\), with \(\epsilon_e=(-1)^{\kappa_e}\) and \(c_e=-\epsilon_e\kappa_e r_e^2\); reversing the edge uses its inverse. Tree transport writes every branch residue in terms of one root value \(X\). The non-tree edges then give fixed-point constraints from the corresponding root-based cycle holonomies.

- A holonomy \(z\mapsto z+C\) requires \(C=0\bmod h\).
- A holonomy \(z\mapsto-z+C\) requires \(2X=C\bmod h\). All such \(C\)'s must agree, and their common value must be divisible by \(\gcd(2,h)\).

These tests are sufficient because all other branch residues are already obtained from the tree. With pinned vertices, intersect the allowed root values with their inverse tree readings. Over an even \(h\), a compatible reflected holonomy leaves exactly two possible root residues when no vertex is pinned. Thus the hidden binary ambiguity is the kernel of multiplication by two, not a failure to choose a routing path.

For unequal \(h_e\), one can at least solve the finite problem exactly via the integer linear system that adds a separate slack variable \(h_e t_e\) to each edge and applies Smith normal form. The graph embedding step requires no additional bookkeeping once a residue solution is found. These are finite arithmetic graph realizations, not an identification with a global number-theoretic object.
