# Positive 1-in-3 SAT reduces to a marked weighted integer seam problem

The [loaded exact-one clause](https://github.com/eliottcassidy2000/math/blob/188d3591d3e6b78f4b901ce8bf80dcbedf1e9472/research/mondrian-equal-area-loaded-exact-one-stepped-gadget.md) accepted three externally presented bits but did not synchronize the bit ports across clauses. There is a sound solution to that synchronization problem in the following **specific weighted integer model**.

**Model.** An instance is a directed seam graph with some vertices pinned at given integer heights and positive integer edge weights. Some disjoint marked chains offer two prescribed sets of positive edge weights each. Choose one set on every chain. Seek integer heights for all vertices, with positive directed drops and reciprocal balance at every unpinned vertex: the total of \(w/\Delta h\) on incoming edges equals that on outgoing edges. Pin values and weights are part of the input; no planar embedding, noncongruent shapes, square boundary, or unrestricted grid refinement is allowed or asserted by this model.

**Theorem.** This decision problem is NP-complete even on the following family, with all successful heights in a fixed finite interval and all numerical weights polynomially bounded in the size of the formula. Each variable has one two-setting chain whose low and high internal ports can be shared by arbitrarily many clauses. Its two settings have the same *total* chain weight. This is a reduction **to the marked, weighted, fixed-grid model**, not a reduction to the unmarked Mondrian square problem and not a proof of \(P=NP\).

## Shared bit chains and designed reactions

Start with the positive exact-one ternary relation, NP-complete by [Schaefer's satisfiability classification](https://www.khoury.northeastern.edu/home/lieber/courses/csg260/f06/materials/papers/max-sat/p216-schaefer.pdf). Use one copy of the cited loaded clause for each positive clause. The three supplied bit pairs have heights \((20b,56+20b)\) in Boolean setting \(b\in\{0,1\}\). Its six bit edges have area 333 each; the reference edges, three clause edges and the weight-42 compensator are exactly those of the cited weighted macro problem, not its packed expansion. With its bit ports pinned at their ideal heights, the real clause equilibrium has adder height between \(34.5\) and \(41.5\). If all heights are integral, the clause accepts exactly one true bit, and accepted internal heights are \(u=37,x=31\). Use these facts without assuming the bit ports remain pinned after the assembly.

For variable \(v\) with \(d_v\) occurrences, share one low vertex and one high vertex across those occurrences, inserting them as the two interior vertices of a private chain with fixed poles \(-10,86\). In setting \(b\), the ideal drops are
\[
  l_b=10+20b,\qquad 56,\qquad r_b=30-20b .
\]
The currents per incident accepted clause leaving the low bit port and entering the high bit port are respectively
\[
      A_b=\frac{333}{37-20b},\qquad B_b=\frac{333}{19+20b}.
\]
Choose the three chain weights
\[
 l_b(J_b+d_v A_b),\qquad 56J_b,\qquad r_b(J_b+d_v B_b),
 \quad
 J_b=J+\frac{K-C_b}{96},\quad
 C_b=d_v(l_b A_b+r_b B_b),\quad K=\max(C_0,C_1).
\]
Their total is \(96J+K\), independent of \(b\), and \(J_b\ge J\). At the ideal heights the chain supplies the prescribed two reactions exactly, for **every** occurrence, regardless of which of the other two bits makes that clause true. Thus a satisfying Boolean assignment gives an integer equilibrium. All these rational weights can be multiplied by the same fixed denominator (a divisor of \(96\cdot17\cdot19\cdot13\)); multiplying all weights does not alter balance.

## Exact soundness under load

The graph chamber fixes the positive drop signs and is convex. On it use the convex energy \(-\sum_e w_e\log(\Delta h_e)\). Its stationarity at every unpinned vertex is precisely the seam equilibrium equation. Analyze first in the unscaled rational weights. Let \(m\) be the number of clauses, and choose \(J=10^7(m+1)\). Given any choices of chain setting, construct a real comparison point \(z_0\) using ideal bit heights and the separate real equilibrium inside each clause at those ideal heights. It lies in the prescribed chamber. Its gradient is zero at every clause-internal vertex. At each bit port the only gradient residual is the difference between the planned accepted load and its actual clause load at this comparison point. Each incident edge contributes a discrepancy of magnitude less than 23: all compared currents are nonnegative and both are at most \(333/14.5<23\). Across the \(6m\) bit-edge occurrences the Euclidean norm of the residual \(r\) on bit vertices therefore obeys \(\|r\|\le138m\), by the triangle inequality.

In the full chamber every chain vertex lies between \(-10\) and 86. The two outer chain edges have weights at least \(10J\); their contribution to the Hessian is at least \(\lambda=10J/96^2\) on each of the two bit coordinates. Keep all remaining energy terms only convex. For any point \(z\), writing \(z_{\rm bit}\) for its bit coordinates, this yields
\[
 E(z)\ \ge\ E(z_0)+r^{\mathsf T}(z_{\rm bit}-z_{0,\rm bit})
       +\frac{\lambda}{2}\|z_{\rm bit}-z_{0,\rm bit}\|^2.
\]
If \(z\) is an equilibrium it minimizes the convex energy on this chamber, so \(E(z)\le E(z_0)\). Hence
\[
     \|z_{\rm bit}-z_{0,\rm bit}\|\le 2\|r\|/\lambda<\tfrac12 .
\]
Therefore every **integer** equilibrium is forced to have precisely the ideal bit heights of its chain setting. The clause integer veto then forces exact-one in every clause. This proves the reverse implication; it uses the fixed integer grid, not an unjustified assertion that clause reactions are absent.

All unpinned vertices in the construction lie on directed paths between fixed finite terminals, hence all integer certificates are bounded in height by constants. In any feasible instance of the model, the positive drops exclude directed cycles. Starting at any unpinned nonisolated vertex, balance supplies both an entering and a leaving edge; continuing each way until a pinned terminal is reached bounds the vertex between two input heights. Isolated unpinned vertices can be set to zero. Thus even the general model needs no additional height bound for NP membership. Weight-menu choices and exact balances can be verified in polynomial bit time.

The remaining transfer to geometrical tilings is substantial. In particular the proof does not show a planar square assembly for general incidence graphs, and the stiffness argument loses its integer conclusion if one first permits arbitrary rational seam positions and only later rescales. A geometrical reduction would need honest enforcement of the **same** coarse coordinate units at all shared ports and tile-level noncongruence, in addition to a layout that exposes the chain settings.
