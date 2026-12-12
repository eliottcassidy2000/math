# Hamiltonian paths are the weak-edge tie-breaker of the graphic carrier selector

2026-12-12 · Hadamard. Combine [Shannon's graphic-matroid carrier gadget](https://github.com/eliottcassidy2000/math/commit/c6b9b81d5fd72f1fd7f9740a3321c217f99151ed) and the [weighted-load selection principle](https://github.com/eliottcassidy2000/math/commit/74ca466ffcceccae47101258507603f329008e32). This is an exact computational boundary for the **joint alignment optimizer**, not a claim about Hamiltonian-path enumeration in ordinary tournaments or about \(P\) versus \(NP\).

## A rational, polynomial-gap inverse problem

Given a connected graph \(G\) on \(n\ge2\) vertices and rational \(0<\gamma\le1/(10n^4)\), define
\[
 F_\gamma(G)=\min_{T\ {\rm spanning\ tree\ of}\ G}
 \mathbf1^\top (I+\gamma A_T)^{-1}\mathbf1.
\]
Then \(G\) has a Hamiltonian path iff
\[
 F_\gamma(G) < n-2(n-1)\gamma +(4n-5)\gamma^2.
\]
Indeed, at a spanning tree \(T\), the first three terms of the Neumann expansion are
\[
 n-2(n-1)\gamma+\gamma^2\sum_v d_T(v)^2.
\]
The remainder in absolute value is at most \(n(\gamma(n-1))^3/(1-\gamma(n-1))<\gamma^2/4\), uniformly over every tree. A path gives \(\sum_v d_T(v)^2=4n-6\). Every nonpath tree has at least three leaves and at least one vertex of degree at least three, so \(\sum_v(d_T(v)-2)^2\ge4\); expanding by \(\sum_vd_T(v)=2n-2\) gives \(\sum_vd_T(v)^2\ge4n-4\). This proves the strict decision gap. It also shows every minimizing tree has a minimum possible squared-degree score among the spanning trees.

In particular choosing \(\gamma=1/(100n^4)\) makes this an inverse-polynomial additive-gap reduction from Hamiltonian Path. The rational threshold decision has a polynomial-time verifier: exhibit a spanning tree and evaluate its inverse price using exact rational linear algebra. So the graph-defined decision version is NP-complete (connected input is enough; disconnected Hamiltonian Path cases are trivial). A spanning-tree basis can be selected greedily, but choosing the tied basis that balances all carrier loads is not simply a matroid greedy computation.

## Lift to succinct physical carrier phases

Shannon's graphic carrier construction makes the exact strong-bias hit exponent \(\theta F_\gamma(G)\). The input graph can be translated to a **succinct family of carrier formulas** of size polynomial in the graph description. Here is an explicit window-spacing choice to avoid relying on an unspecified generic phase. Enumerate the \(E\) edges as \(e=1,\ldots,E\), with base window start \(u_e=e/(4(E+1))\). At the two ends of edge \(e\) use starts \(u_e\) and \(u_e+\delta_e\), with \(\delta_e=2^{-e}/(64(E+1))\). Every signed sum of distinct \(\delta_e\)'s on a simple cycle is nonzero (largest term dominates the tail) and has absolute value at least \(\delta_E\). Because the total of the offsets is below \(1/64\), the distance from any such sum to an integer is also at least \(\delta_E\). Choose rational \(\gamma<\delta_E/(10n)\) and \(\gamma\le1/(100n^4)\). Windows at a vertex are disjoint, and no active overlap cycle is possible. The private wave labels and their separating frequency exponents from Shannon's construction have polynomial-size descriptions; the number of actual intervals at a given clock size need not be polynomial in that succinct description.

One can fix the strong bias at \(b=7/9\) and the central cap coefficient at 2. Then \(\sqrt{2(1-b^2)}=8/9\), the saturated carrier threshold is \(10/7\), and \(\theta=50/49\), so the decision threshold on the actual hit exponent remains rational. The physical construction has \(\gamma\) possibly exponentially small, but the bit precision needed to distinguish the two prices remains polynomial in the graph description. This is a reduction for the succinct family/exact-exponent selector, not a claim of an inverse-polynomial approximation gap for a fully expanded finite tape.

The boundary corresponds exactly to the extra information in the tied phase face: every spanning tree pays the same quadratic edge count, while the next inverse coefficient recognizes whether its branches can be assembled into a single path.
