# Joint exact lengths and square-root residue histograms

The [square-root histogram switches](https://github.com/eliottcassidy2000/math/commit/e18d76d32cac7ff1cffac8c3380da9dc865cd0ba) and the [full-budget exact-length stop rule](slack_seminar_square_sum_exact_lengths_sqrt_budget_20261209.md) can be combined without passing through a path that loses either condition. The trick is to split switches into a modular block and a length-only block.

**Theorem.** Fix an even root modulus \(M\ge2\). There are \(c_M,C_M>0\) such that all the following requests can be met in the genuine square-sum graph for large \(N\). Delete a set \(Z\); prescribe disjoint pairs \(x_i,y_i\), exact edge-lengths \(\ell_i\), and, for each \(i\), a histogram vector \(h_i\in(\mathbb Z/d_i)^M\) of the square roots of its path edge sums modulo \(M\), with \(d_i\ge1\). Assume
\[
 |Z|+\sum_i\ell_i\le c_M\sqrt N,\quad
 \ell_i\ge C_M d_i,\quad
 \sum_r h_i(r)\equiv\ell_i\pmod{d_i}.
\]
If \(d_i\) is even, additionally assume the sum of \(h_i(r)\) on odd residues agrees with \(x_i-y_i\bmod2\). Then the prescribed pairs have vertex-disjoint paths realizing both the exact lengths and the histograms modulo \(d_i\). Those two modular conditions are necessary. No other congruence is needed within these length and deletion budgets.

## Available switches and their modular sum

Use one fixed odd root residue \(o_*\). A triangle switched from its direct edge to its two-edge route changes the histogram by one of these vectors, each of total weight 1:
\[
 e_r\quad(r\text{ even}),\qquad
 e_o+e_{o_*}-e_0\quad(o\text{ odd}).
\]
For the first, choose the direct root of class 0 and the detour roots of classes 0 and \(r\). For the second use direct class 0 and odd detour classes \(o,o_*\). These are possible with distinct roots of order \(\sqrt N\) and with all squares in \([N/2,3N/4]\): the roots have an even number of odd entries, so the solutions for the three vertices are integral and in bounds. Each of the finitely many types has \(\Omega_M(N^{3/2})\) triangles by fixing the three residue classes and varying the roots. The [sixth-moment triangle packing](slack_seminar_square_sum_exact_radius_two_and_triangle_packing_20261209.md) then supplies \(\Omega_M(N)\) vertex-disjoint triangles **for each type**. These reservoirs need not be disjoint from one another in advance: avoiding all used vertices discards at most that many triangles in each reservoir.

Take residues modulo \(d\). For each odd \(o\ne o_*\) choose its switch coefficient in \(\{0,\ldots,d-1\}\) to satisfy the required count. The remaining odd equation uses \(2e_{o_*}-e_0\), so it can be solved exactly when the required total odd change is even if \(d\) is even, and always if \(d\) is odd. Finish the even coordinates individually, adjusting the count in class 0 after the negative terms. Thus \(d-1\) copies of each type suffice, with at most \(T=M(d-1)\) modular detours selected. Any base path already has the necessary endpoint parity for its total odd-root count because those, and only those, edges change vertex parity.

## Preserve exact length after the modular choices

Let \(D\) be the absolute robust-diameter bound. First lay out all \(T\) modular switches, and at least \(T+2D+1\) extra class-0 switches reserved for length only. Connect them with base direct edges and connectors of length at most \(D\), protecting every unused triangle vertex. With \(C_M\) large enough this initial base length is below \(\ell-T-(2D+1)\). Append more class-0 switches until the base length first reaches that threshold. Since each step is at most \(D+1\), the final connector of length at most \(D\) leaves slack between \(T\) and \(T+2D+1\), inclusive.

Compute the histogram of this full base path. Its required change is solved in the modular block using at most \(T\) detours. The remaining slack is nonnegative, at most \(T+2D+1\), and divisible by \(d\), because each switch adds one edge and the total histogram residue was prescribed to agree with \(\ell\). Spend that many class-0 detours, in multiples of \(d\), leaving every histogram coordinate unchanged modulo \(d\).

Throughout, forbid other terminals and every previously reserved vertex except the current connector endpoints. The total occupied budget is \(O_M(\sum_i\ell_i)\), within the robust diameter range after choosing \(c_M\) sufficiently small. The disjoint linear reservoirs survive this \(O_M(\sqrt N)\) use. This construction only controls histograms modulo \(d_i\), not the raw integer counts in every residue class.
