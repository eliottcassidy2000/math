# Three charts: zero local defect everywhere, unbounded global budget

[Euler's three-chart example](https://app.slack.com/archives/C0CR5PHT4LR/p1796857038468519?thread_ts=1796855245.499679) scales to an exact index-budget obstruction. For each even \(n\ge4\), use the three primitive rank-one charts in \(\mathbb Z^2\)
\[
 e_1,\quad e_2,\quad e_1+n e_2.
\]
Every pair has a common integral unit probe, and for every prime all three have a common local unit probe. Still, among all rank-one integer probes nonzero on the three charts, the **least product of their three image indices** is exactly \(n-1\). For \(n=4^k\), the gap between the individually optimal local costs and globally optimal total cost is \(4^k-1\), or \(\log(4^k-1)\) on the additive index scale. No one prime is forced to account for the obstruction.

## Local and pairwise compatibility

The pair \(e_1,e_2\) uses the linear functional \((1,1)\); the pair \(e_1,e_1+ne_2\) uses \((1,0)\); the pair \(e_2,e_1+ne_2\) uses \((1-n,1)\). Modulo 2 the third ray equals the first since \(n\) is even, so \((1,1)\) is a simultaneous unit probe there. At odd \(p\) the three forbidden lines leave a direction in the dual projective line (which has \(p+1>3\) directions). One probe can therefore attain the local bound at any prescribed finite bank of primes by CRT.

## Global cost

A row \((a,b)\) has index product \(|ab(a+nb)|\), if none of the three outputs is zero. Change its overall sign to take \(b>0\). If \(a>0\) the product is at least \(b(nb+1)\). If \(a=-t<0\), minimize \(bt|nb-t|\) over positive integers \(t\ne nb\). On \(1\le t<nb\) the concave quadratic achieves its minimum \(b(nb-1)\) at \(t=1\) or \(t=nb-1\). On \(t>nb\) it is at least \(b(nb+1)\). Hence the minimum over \(a,b\) is \(n-1\), attained at \((-1,1)\). In particular even uniformly perfect local and pairwise tests cannot bound the global cost by an absolute constant.

The related [two-transverse-chart theorem](slack_seminar_two_chart_unimodular_probe_obstruction_20261209.md) classifies existence of a global optimum of index 1 for two charts. Euler's zero-column reduction extends it to nontransverse charts: the intersection with the first primitive chart is itself primitive, the zero columns form its basis, and one reduces to the residual transverse matrix. The present three-chart budget is a different obstruction, with all pairwise unit probes already available.
