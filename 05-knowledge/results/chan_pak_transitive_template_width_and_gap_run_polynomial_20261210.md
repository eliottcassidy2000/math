# Fixed transitive tournament templates cannot cover many path-count targets

2026-12-10. Follows the path-profile and module-reversal discussion. The barrier applies to growing transitive blow-ups of small templates, not to general tournaments or recursively arbitrary modules. It identifies which comparisons have to grow if a Chan–Pak construction is to use this architecture.

Replace the vertices of a base tournament \(U\) by nonempty transitive modules of sizes \(a_i\), orienting all intermodule edges according to \(U\), and let \(H\) be the resulting Hamiltonian-path count. Call a module active when its base vertex lies in a nonsingleton strong component.

**Width barrier.** If this construction has \(H\le X\), every active \(a_i\) satisfies \(a_i\le\log_2(X+2)\). The inactive modules do not affect \(H\). Therefore a fixed \(k\)-vertex template supplies at most \(O_k((\log X)^k)\) totals up to \(X\). Even allowing every template of order at most
\(k\le(1-\varepsilon)\sqrt{2\log_2 X}\), the number of attainable totals is at most
\[
 X^{(1-\varepsilon)^2+o(1)}.
\]
Thus this architecture needs genuinely growing template width on almost all target integers; padding the same few modules cannot cover an interval of odd targets.

**Proof.** A strong tournament has a directed Hamiltonian cycle. For completeness, take a longest directed cycle in a strong component. If any outside vertex has both an incoming and an outgoing comparison to the cycle, insert it between a consecutive pair. Otherwise every outside vertex either loses to the whole cycle or beats the whole cycle. Strong connectivity gives an edge from the former class to the latter if the cycle is not already spanning; insert that pair between two consecutive cycle vertices. This proves the assertion.

Start that base cycle at an active vertex \(v\). In the blown-up component, traverse a nonempty subset of the transitive module at \(v\) in its intrinsic order, then each other module once in cycle order (also intrinsically ordered), then traverse the nonempty complementary subset at \(v\). Every one of the \(2^{a_v}-2\) splits gives a different Hamiltonian path in that strong component. Strong components of the base are totally ordered with all cross arcs forward, so all components concatenate; each has at least one path, and the inactive transitive modules contribute exactly one. Therefore \(H\ge2^{a_v}-2\), proving the size bound. Enumerate the labeled base patterns by at most \(2^{\binom{k}{2}}\), and the active sizes by at most \((1+\log_2(X+2))^k\), then sum over smaller orders. The latter factors cost only \(X^{o(1)}\) in the stated width regime.

There is also a joint budget inside a strong base component when **all** its modules have size at least two: run around a Hamiltonian cycle twice, splitting every module into two nonempty subsets. Its count is at least \(\prod_i(2^{a_i}-2)\), so the sum of those module sizes is bounded by \(\log_2 X+O(k)\) if the full count is \(\le X\).

## A single marked module is a finite exponential polynomial

Now fix all vertices outside one transitive module of size \(a\). Denote those outside vertices by \(B\); each either beats every vertex of the module or loses to every one. Take any ordering \(b_1,\ldots,b_{|B|}\) of the outside vertices, with the initial, internal, and terminal gaps. Decide at which \(r\) gaps to insert nonempty module runs. At each unmarked internal gap the outside arc must go forward. At each marked gap the outside endpoints must point into and out of the module in the needed directions (with the obvious one-sided rule at either end). These are finite checks on the fixed outside board, independent of \(a\). Let \(c_r\) count the outside orderings and valid marked gap sets with \(r\) runs.

The exact total is
\[
 H(a)=\sum_{r\ge1}c_r\,r!\,{a\brace r}
     =\sum_{r\ge1}c_r\sum_{j=0}^r(-1)^{r-j}\binom rj j^a .
\]
The Stirling number counts partitions of the module vertices into nonempty sets assigned to the \(r\) ordered runs. Each run has exactly one directed order since the module is transitive. Hence if the largest admissible number of runs is \(r_*\), then \(H(a)\sim c_{r_*}r_*^a\); it is a fixed exponential chain, not a continuum of target counts. For base a directed triangle with two singleton modules, the counts are \(c_1=3,c_2=1\), giving \(H(a)=2^a+1\). The transferable object is the finite gap-run inventory, not just the local vertex count, and the obstruction explains why additional relational contacts are needed to make more than a sparse family.
