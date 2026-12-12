# Cyclic phase-Gram prices realize arbitrary binary relation tables

**Proved.** Give each of \(k\) variables a private finite nonempty alphabet and prescribe any collection of binary relation tables on distinct pairs of variables. With just one extra anchor carrier, the signed-clock phase model realizes the maximum number of simultaneously satisfiable tables. Physical phases need not be on the designed grid. At small coupling every minimizing decoded alignment is a maximum-satisfaction assignment, and the exact strong-bias price is a finite Gram resolvent minimum over feasible alphabet assignments. This extends [Riemann's common rounding for graph coloring](riemann_twisted_coupon_phase_coloring_and_max_q_cut_20261212.md): the relations can be asymmetric, inhomogeneous, and can distinguish particular letters rather than only equality or inequality.

## Private alphabets from distinct differences

Number all \(n\) alphabet entries across all variables by distinct integers \(a\in\{1,\ldots,n\}\), and set \(s_a=(2n^2+1)a+a^2\). Distinct ordered nonzero differences \(s_b-s_a\) are distinct: the leading linear term first fixes \(b-a\), since the remaining difference of two quadratic terms has magnitude \(<2n^2+1\); dividing the quadratic difference by nonzero \(b-a\) then fixes \(a+b\). Use a cyclic phase grid of mesh \(\delta=1/P\), with integer \(P>10\max_a s_a\); the signed differences are still unambiguous modulo \(P\).

Let \(e\) be the number of constraint pairs and put \(W=e+1\). Use a carrier indexed 0 as anchor. For pair \(0,i\), place one matched window type at offset \(s_a\delta\) of width \(W\gamma\) for each letter \(a\) of variable \(i\). For a constrained pair \(i<j\), use one matched window type at offset \((s_b-s_a)\delta\), of width \(\gamma\), for each allowed ordered pair \((a,b)\). Nonconstraint pairs need no window. List all \(T\) types. Place the first window of type \(h\) at \(1/3+h\delta/(10T)\), the second at this point plus its designated offset, and take \(W\gamma\ll\delta/(T+k^2)\), small enough also for the price comparison below. Thus each row's windows are disjoint, all away from the seam. As in the coloring construction, fill a type's two copies with the same square-wave texture and use widely separated frequencies on all unequal types and private backgrounds. Use frequencies diverging as fixed different powers of \(\log m\) at sampling size \(m\), so every mismatched-texture overlap is \(o(1)\), uniformly over physical phases. The templates are antiperiodic outside the basic period and have polylogarithmically many jumps.

For an alphabet assignment, place the anchor at phase zero and variable \(i\) at its letter's phase \(s_a\delta\). A match occurs at exactly the designed allowed offsets. The valid limiting Gram \(I+\gamma A\) has entry \(W\) in \(A\) for every anchor link, entry 1 for each satisfied table, and 0 elsewhere, with zero diagonal. No other relation can masquerade as a match, by the distinct-difference property; both copies of a selected type have exactly the same local texture and no seam crossing.

## Decode arbitrary phases and force validity

For arbitrary physical phases \(\phi_i\), round with one common offset \(U\) uniformly in \([0,\delta)\):
\[
 B_i=\left\lfloor(\phi_i+U)/\delta\right\rfloor\bmod P.
\]
For each pair there is at most one window type that can match, by the offset spacing. If it matches at displacement \(t\delta+\varepsilon\) modulo one, the rounded difference is \(t\) modulo \(P\) except for a set of \(U\) of relative length \(|\varepsilon|/\delta\le W\gamma/\delta\). A union bound over the pairs proves that some common origin preserves every matched displacement. Negative overlap at a signed wrap can only lower the entrywise upper bound and is immaterial to this decoding.

For a rounded tuple, form a nonnegative symmetric weight matrix \(A_B\) with weights \(W,1,0\) by testing its grid differences against the allowed offsets, even if a variable's anchor difference is not a letter. The actual Gram is entrywise at most \(I+\gamma A_B+o(1)\). A rounded tuple with an invalid letter has total edge reward at most \(W(k-1)+e<Wk\), even granting it every satisfiable grid difference among the other pairs. Every valid assignment has reward at least \(Wk\). Among valid tuples, total reward is just \(Wk\) plus the number of satisfied binary constraints.

For the [strong-bias phase-Gram formula](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154), each \(A_B\) has bounded row sum \(J\le kW+k\), and for \(\gamma J\) small enough \(x=(I+\gamma A_B)^{-1}\mathbf1\) has all entries in \((0,1]\) by the Neumann estimate and the nonnegative entries of \(A_B\). The supporting probe \(x\) gives the lower bound \(\mathbf1^\top (I+\gamma A_B)^{-1}\mathbf1-o(1)\) on normalized price for the actual physical tuple. At actual valid grid phases this bound is attained in the limit by the common kink tilt. The uniform expansion
\[
 \mathbf1^\top(I+\gamma A_B)^{-1}\mathbf1
 =(k+1)-2\gamma\sum_{i<j}(A_B)_{ij}
     +O\big((k+1)(\gamma J)^2/(1-\gamma J)\big)
\]
shows that one integer unit of reward strictly wins over the entire remainder when \(\gamma\) is small enough. This excludes all invalid tuples, then excludes every suboptimal constraint count. Therefore the exact limiting price, in units of the one-root exponent, is the minimum of the displayed resolvent over valid alphabet assignments. Unlike its linear leading term, it can distinguish different satisfaction patterns of equal size.

As a feasibility corollary, any fixed finite higher-arity constraint relation can be included by adding one tuple variable whose alphabet is its allowed tuples, and checking each coordinate for equality by a binary table. This preserves satisfiability (not necessarily the number of satisfied original constraints when one cannot satisfy all of them). For example one can encode a list-coloring instance on a finite unit-distance graph, add pinned placements, and check literal compatibility in the matrix price. This is a finite reduction; it gives no new bound on the chromatic number of the plane.

**Audit.** Verified 4,600 ordered tag differences without collisions through alphabet size 24, and 640 exact common-origin grid fixtures through ten carriers. The continuous window estimates and the price reduction above are independent of the finite fixtures.
