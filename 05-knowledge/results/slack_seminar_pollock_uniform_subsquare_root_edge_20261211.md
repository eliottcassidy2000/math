# A uniform Pollock edge law below the square-root scale

December 11, 2026. [Euler's continuum cusp](https://app.slack.com/archives/C0CR5PHT4LR/p1796950252330489) used a strip wider than the square-root side scale. [The microscopic law](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md) gave the distinct-field correction in a double limit. A single elementary large-square sieve brings the two into one simultaneous range.

Write \(N=H^{1/3}\), let \(L=\epsilon N\), and suppose \(\epsilon\to0\). In the outer strip \(3N^2-LN<D<3N^2\), the number of ordered exceptional \(J=1/9\) ratios is
\[
 (1+o(1))\frac{\mathcal D}{16}L^2,\qquad
 \mathcal D=\prod_{\ell\ {\rm odd}}(1-1/\ell)^2(1+2/\ell),
\]
under the weaker condition \(L/N^{1/3}\to\infty\). If also \(L/N^{1/2}\to0\), the number of **distinct** fields is simultaneously
\[
 (1+o(1))\frac{7\mathcal D}{240}L^2.
\]
Thus the \(7/15\) ratio is attained in a truly growing strip below the square-root threshold, not just after taking the limits in succession.

## Two short intervals and one large-square estimate

The two cusps force cofactors 1 and maximal parity reduction. Use the representative with the larger factor \(d=3b+8j\), \(b\) odd and \(j\ne0\). Both \(|b-N|\) and \(|j|\) are \(O(L)\). The exact cubics in the microscopic note show that the normalized feasible region, scaled by \(L\) in both directions, differs by \(o(1)\) a boundary displacement from the two triangles given by
\[
 b-N\le-2j\ (j>0),\quad b-N\le-j\ (j<0),\qquad
 -6(b-N)-8j<L .
\]
Indeed the height and product errors after their linear terms are \(O(L^2/N)=o(L)\) in the coordinates. The positive and negative areas are \(L^2/48, L^2/24\). For any fixed small-prime cutoff \(P\), counting the CRT residues over these triangles is ordinary Riemann summation: each residue class contributes its common normalized area asymptotically, and the perturbed boundary contributes \(o(L^2)\).

For an interval of length \(O(L)\) centered at a positive quantity \(\asymp N\), the count of integers with a prime-square divisor \(\ell^2\), \(\ell>P\), is
\[
 O(L/P+N^{1/3}).
\]
To prove it, split the prime at \(T=N^{1/3}\). Up to \(T\), sum \(O(L/\ell^2+1)\). Above \(T\), write the integer as \(m\ell^2\) with \(m\ll N/T^2\). For fixed \(m\) the interval for \(\ell\) has length \(O(L/\sqrt{mN})\). Counting even all integers in that interval, then summing \(m\), gives \(O(L/T+N/T^2)\). This is uniform in the interval endpoints. Apply it to \(b\) and \(d\); each such bad value has \(O(L)\) possible partners. Thus the discarded pairs cost \(O(L^2/P+LN^{1/3})\).

If an odd prime \(\ell>P\) divides both \(b,d\), it divides \(j\); since \(j\ne0\) and \(|j|=O(L)\), it is \(O(L)\). There are \(O(L/\ell)\) nonzero eligible multiples of \(\ell\) for \(j\) and \(O(L/\ell+1)\) for \(b\), so summing costs \(O(L^2/P+L\log L)\). These errors are negligible, after \(P\to\infty\), when \(L/N^{1/3}\to\infty\). The fixed-prime densities from the microscopic result, with the \(1/2\) parity factor for \(b\), give \(\mathcal D/2\) per unit area. Both ordered chart signs therefore give the first asymptotic.

## Why no new field coincidences appear in the growing range

Put \(n=\lfloor N\rfloor\), \(b=n+h\), so \(h=O(L)\) is an integer. A radicand has polynomial \(3n^2+(6h+8j)n+3h^2+8jh\). If two linear coefficients differ, their contribution to the difference is at least \(n\), while the two constant terms differ by \(O(L^2)=o(N)\) under \(L=o(N^{1/2})\). Thus equality at a given large \(n\) is possible only for equal linear coefficients and equal constants, i.e. for an identical polynomial. Besides equality of candidates, this is exactly \(3\mid j,\ (j,h)\mapsto(-j,h+8j/3)\). In the positive-\(j\) branch with \(3\mid j\) the negative counterpart always passes the height bound: after the swap the linear height margin is at least \(j/3\ge1\) in the \(b\)-coordinate, and the uniform nonlinear correction is \(O(L^2/N)=o(1)\). The product and squarefree gates are unchanged. Thus exactly one field must be subtracted for each successful positive \(j\) divisible by three.

The same short-interval sieve holds for this subchart. Restricting \(3\mid j\) lowers the local co-prime squarefree area density by the factor \(1/5\): one third of \(j\)'s qualify, and conditionally the local factor at 3 is \(4/9\) instead of \(20/27\). The positive triangle has area \(L^2/48\). Thus the number to subtract from the unordered count is \((\mathcal D/2)(1/5)L^2/48=\mathcal D L^2/480\), leaving \(\mathcal D(1/32-1/480)L^2=7\mathcal D L^2/240\). The cutoff \(L=o(N^{1/2})\) here is for excluding numerical field coincidences, not for the sieve on ordered ratios.
