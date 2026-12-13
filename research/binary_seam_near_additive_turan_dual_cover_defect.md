# A quadratic edit lower bound for nearly additive binary seam lifts

[Hadamard's additive-address obstruction](https://github.com/eliottcassidy2000/math/commit/62ad8693ff075c87f6666baf332a8b9e1f9ed8cd) rules out the bare address \(i+j\) in both rows of every edge of \(K_{2^e}\) when \(e\ge4\). This is quantitatively stable: correcting a lift is not possible with only O(2^e) renamed comparisons. The number of required renamed comparisons is \(\Omega(4^e/e)\) for every choice of row coordinates and common additive indexing. Combined with [Euler's affine dual covering identity](https://github.com/eliottcassidy2000/translations/commit/714be8301e7530e3bb80ab3db1b3beed060ae4e8), the same bound also prices the covering defect before those edits.

## Any one set of additive agreements is small

Put \(q=2^e\), and index the rows by \(E=\mathbb F_2^e\). Arbitrarily identify each projected row with E. Call an edge **additive** when both its local labels equal \(i+j\). Suppose linear functionals \(\ell_i\) are proposed at the rows. On any clique of edges on which the additive comparisons would be legal, irrespective of the actual labels, one has
\[
(\ell_i+\ell_j)(i+j)=1.
\]
Pick one index r of the clique as reference, and for each other index set \(z_i=(i+r,\ell_i+\ell_r)\in E\oplus E^*\). In the standard split quadratic form \(Q(x,\ell)=\ell(x)\), the edge to r gives \(Q(z_i)=1\), and any edge between the other rows gives \(Q(z_i+z_j)=1\). Thus their polar Gram matrix has zeros on the diagonal and ones off the diagonal.

If there are d nonreference rows this Gram has rank d for d even and d−1 for d odd. Hence a clique can have at most \(2e+2\) vertices. Two parity improvements matter:
1. If \(d=2e+1\), the full ambient space is spanned, and the all-ones radical of the Gram matrix forces the sum of its vectors to be zero. But its Q value is \(d+\binom d2\), congruent to \(1+e\). Thus this case requires e odd.
2. If \(d=2e\), the vectors are a basis and its Q values are \(\mathrm{wt}(x)+\binom{\mathrm{wt}(x)}2\bmod2\). Its quadratic sign sum is
\[
\sum_{t=0}^{2e}\binom{2e}{t}(-1)^{t(t+1)/2}
=2^e\big(\cos(e\pi/2)-\sin(e\pi/2)\big).
\]
The standard split form has sign sum \(2^e\), obtained by summing \((-1)^{\ell(x)}\) first over \(\ell\). Thus d=2e, and consequently any larger d, is excluded when \(e\equiv1,2\bmod4\).

A unified upper bound for the clique number is therefore
\[
r_e=
\begin{cases}
2e+1& e\equiv0\bmod4,\\
2e& e\equiv1,2\bmod4,\\
2e+2& e\equiv3\bmod4.
\end{cases}
\]
No claim of attaining this clique bound with the distinct first coordinates is needed.

## Turán forces a macroscopic edit cost

For arbitrary \(\ell_i\), take the graph whose edges satisfy the *ideal additive* equation above. Its clique number is at most \(r_e\). If \(q=a r_e+b\) with \(0\le b<r_e\), Turán gives at least
\[
T(q,r_e)=(r_e-b)\binom a2+b\binom{a+1}{2}
\ge \frac{q^2}{2r_e}-\frac q2
\]
illegal ideal comparisons. In a legal physical lift, each such edge must have at least one endpoint chart label different from its ideal value. If all chart edits are relegated to designated rows, at most \(r_e\) rows can remain unedited, since any unedited set would be a clique of legal additive comparisons. For example e=4 gives \(q=16\), \(r_e=9\), and at least seven exceptional edges; the lower bound then grows quadratically divided by e.

More generally, if the actual row charts differ from the additive ideal on D edges, the number of illegal **actual** comparisons is at least \(\max(0,T(q,r_e)-D)\). This follows edge by edge: the two tests agree on all but those D edges. Euler's normalized dual-cover defect is consequently bounded as
\[
\sum_{\phi}\left(\#\{i:\phi\in A_i\}-1\right)^2
\ \ge\ 4\max(0,T(q,r_e)-D).
\]
At D=0 every proposed affine dual cover has this positive squared error for e≥4. This neither constructs nor rules out a highly nonadditive dual hyperoval with fitting complement. It rules out treating a small correction to the alternating additive chart as a physical repair.

## Archive draws

- [Pell window fibers](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/05-knowledge/results/riemann_pell_arf_window_fiber_exponential_information_loss_20261211.md): a coarse read can agree on many histories; this estimate instead counts the minimum disagreement necessary in the physical labels.
- [Erdős #40 switching cuts](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/05-knowledge/results/erdos40_tournament_cut_chart_coordination_20261208/README.md): local chart signs require simultaneous cross-comparisons, which here enter the same polar Gram matrix.
- [Four-vertex micro/macro reflection](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/07-reflections/eth-sigma-four-the-four-vertex-tournament-galactic-algorithms-and-the-micro-macrocosm-macmini-20261027.md): a finite exact carrier and a uniform scaling argument are different tests; the latter here is the Turán step following the clique obstruction.

## Exact small additive fibers, and why their solutions are gauge copies

[Gauss's rank-seven enumeration and complement theorem](https://github.com/eliottcassidy2000/math/commit/d4a195fd7619bdd239329f824b4d3ad5084ed710) finds 64 legal local lifts but no full cover for the classical alternating seam. The local count follows from an all-order kernel identity, independently of the complement.

For any dimension e, the difference of two local assignments for the ideal additive edge labels is a function \(i\mapsto g_i\in E^*\) satisfying
\((g_i+g_j)(i+j)=0\). Subtract the constant \(g_0\). Taking \(j=0\) now gives \(g_i(i)=0\), and the other equations give \(g_i(j)=g_j(i)\). The assignment is automatically linear in i: for all k, \(g_{i+j}(k)=g_k(i+j)=g_i(k)+g_j(k)\). Thus the homogeneous kernel is exactly the constants plus alternating bilinear forms, of binary dimension \(e+\binom e2\). Every nonempty local solution set is an affine space of size \(2^{e(e+1)/2}\). In fact it is nonempty precisely for \(e=1,2,3\):
- e=1: use \(\ell_a(x)=ax\).
- e=2, over F₄: use \(\ell_a(x)=\operatorname{Tr}(c a^2x)\) with \(\operatorname{Tr}(c)=1\). Every nonzero difference d gives \(d^3=1\).
- e=3, over F₈: use \(\ell_a(x)=\operatorname{Tr}(a^6x)\). Put \(d=a+b\ne0,t=a/d\). Then \(d(a^6+b^6)=t^6+(t+1)^6=t^4+t^2+1\), which has trace one.
- e≥4: the clique bound forbids all additive edges at once.

The respective exact counts are 2, 8 and 64. In any alternating bilinear graph model \(U_i=\{(x,B(i,x)):x\in E\}\) with the kernel of \(B(i,\cdot)\) equal to \(\{0,i\}\) for \(i\ne0\), all these legal local assignments in e≤3 are equivalent under changes of the seam splitting. An ambient functional \((\alpha,\beta)\) adds \(g_i(x)=\alpha(x)+\beta(B(i,x))\). The kernel property says \(B:\bigwedge^2E\to E\) kills no nonzero decomposable vector. In dimension at most three every nonzero bivector is decomposable, so B is injective. Thus its dual supplies every alternating bilinear form, and \(\alpha\) supplies every constant. There is exactly one gauge orbit on the legal local lifts. This does not put any of the missing large spaces into the complement; Gauss's rank-seven obstruction remains independent.
