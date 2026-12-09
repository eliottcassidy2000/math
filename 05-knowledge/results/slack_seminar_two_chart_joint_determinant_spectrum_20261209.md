# Two transverse charts: both determinant budgets vary in one exact congruence

The [unit-probe theorem](slack_seminar_two_chart_unimodular_probe_obstruction_20261209.md) and [Euler's fixed-first-chart spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796857062235749?thread_ts=1796855245.499679) prescribe a unit determinant on the first chart. That restriction can be removed completely for two transverse saturated rank-\(s\) charts. In the same coordinates, let \(d_1|\cdots|d_s\) be the nonzero Smith diagonal of the bottom block \(B\). The pairs of signed determinants of all integer \(s\)-row probes are exactly
\[
 (x,y)\in\mathbb Z^2,\qquad y\equiv x\det A\pmod{d_1}.
\]
One can restrict to nonzero \(x,y\) to get full-rank readings. The determinant of the first chart is prescribed exactly, not merely up to a unit or at finitely many primes. In particular the problem of minimizing the product of both integral indices is exactly a two-coordinate congruence-lattice problem in every rank.

## Preserve a primitive complement before varying the second determinant

Write the probe as \([P\ X]\), so \(x=\det P\) and the second determinant is \(y=\det(PA+XB)\). The congruence is necessary by reducing \(B\) modulo \(d_1\). For \(s=1\) it is also plainly sufficient. For \(s\ge2\), start with
\[
 P=\operatorname{diag}(x,1,\ldots,1)\,U,\qquad U\in\mathrm{SL}_s(\mathbb Z).
\]
For each prime \(p\mid d_s\), let \(V_p\subseteq\mathbb F_p^s\) be spanned by the columns \(A_i\) with \(i\ge2\) and \(p\mid d_i\). Those columns are independent: the corresponding bottom columns are zero modulo \(p\), whereas the entire second chart is primitive. Also \(\dim V_p\le s-1\). If \(p\mid x\), choose \(U\bmod p\) so the kernel line of \(P\bmod p\) lies outside \(V_p\). Such a choice exists because \(\mathrm{SL}_s(\mathbb F_p)\) acts transitively on lines. If \(p\nmid x\), no choice is needed. The same CRT and special-linear lifting used in the unit-probe theorem produces one integer \(U\) with all these choices, even if \(x=0\).

The prescribed columns of \(PA\) other than the first are now independent modulo every \(p\) for which they are restricted. Temporarily leave column 1 completely free. At each \(p^{v_p(d_s)}\), lift the prescribed columns and fill the unprescribed ones to produce all \(s-1\) independent columns. Complete them using a free first column, adjusting it with a unit cofactor to obtain determinant 1. Lift the CRT result through \(\mathrm{SL}_s(\mathbb Z)\). This gives an integral primitive complement with every desired column congruence except column 1. Restore column 1 first to \((PA)_1\) and then vary it by \(d_1\) times arbitrary integer vectors. Its cofactor vector is primitive because the complement extends to a unimodular basis, so its determinant sweeps exactly the required residue progression, including \(y\). This yields \(X\) in Smith coordinates.

The argument classifies both determinant budgets, not the full joint Smith list. It is a transverse two-chart statement; a third chart can enforce the [separate unbounded index obstruction](slack_seminar_three_chart_unbounded_index_budget_20261209.md).
