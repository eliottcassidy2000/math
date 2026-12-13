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

## A six-vertex parity witness gives a uniform fraction

[Euler's balanced-subgraph criterion](https://github.com/eliottcassidy2000/translations/commit/48989c8dfa7d0ea491fe27a9afb18cebb687433d) sharpens the large-e conclusion beyond the Turán bound. For additive labels \(i+j\), any even set S of distinct vertices of XOR sum zero has balanced **complete graph**: at a vertex i, the sum of its \(|S|-1\) incident labels is
\[
(|S|-1)i+\sum_{j\in S\setminus\{i\}}j=\sum_{j\in S}j=0.
\]
If \(|S|\equiv2\bmod4\), its edge count is odd. For e≥4 take \(S=\{0,a_1,a_2,a_3,a_4,a_1+a_2+a_3+a_4\}\) for four independent vectors. This gives an explicit 15-edge parity certificate. For any proposed covectors, **an odd number of its comparisons fails** in the ideally additive model.

Count all affine images of this six-set, each counted with its group multiplicity if desired. The affine group is transitive on unordered pairs of distinct points (translate one endpoint to zero and send the nonzero difference to the desired one by an invertible linear map), so each edge occurs the same number of times. Every witness contains 15 edges and must contain a failed comparison. Double counting forces at least
\[
\frac1{15}\binom q2
\]
failed comparisons in any ideal additive assignment. Thus a legal nonadditive lift must differ from the additive labels on at least **one comparison in fifteen**, uniformly in e≥4, not just on \(\Omega(q^2/e)\) comparisons. The stronger of this and the previous exact Turán quantity is valid. In the combined chart/cover estimate replace \(T(q,r_e)\) by \(\max(T(q,r_e),\lceil\binom q2/15\rceil)\). At D=0 the unnormalized affine-cover error is at least \(4\binom q2/15\); normalized by the \(q^2\) functionals this gives \(2(1-1/q)/15\). The six-vertex certificates explain why the obstruction is visible globally even though any single low-rank physical address chart can hide it locally.

### Sharp first obstructed rank and a uniform upper comparison

The six-set lower bound is attained in the **ideal** additive sign system for \(e=4\). More generally project \(E\) onto three coordinates and pull back the legal F₈ covectors of the earlier section, making them zero on the remaining coordinates. Edges between different three-coordinate addresses are legal exactly as in dimension three; edges within each of the eight equal-sized fibers are illegal. The number of failures is
\[
8\binom{2^{e-3}}2.
\]
At e=4 this is eight, equal to \(\binom{16}{2}/15\). Thus the ideal additive sign optimization in the first obstructed rank has exactly eight failed comparisons, and in the classical alternating DHO its minimum squared dual-cover defect is exactly 32 by Fourier. This is not a construction of a repaired physical lift or a fitting complement. In large dimensions it bounds the ideal minimum between fractions \(1/15\) and approximately \(1/8\) of the comparison table.

## Equality in the 16-row repair forces parallel matching

In the first obstructed dimension the eight failures do not form an arbitrary matching. At equality in the affine witness double count, every affine image of the six-set has *exactly one* failed edge. Its six addresses form an affine circuit: no four have XOR zero, and therefore every triple and every quadruple drawn from it is affinely independent. Any pair of incident failed edges can be embedded in a circuit by affine transitivity on triples. Any two disjoint failed edges with different additive differences can likewise be embedded, since their four endpoints have nonzero XOR and hence are affinely independent. Either pair would violate the exactly-one condition.

Thus every two failed edges at equality are disjoint and parallel, that is, share the same nonzero additive difference d. At \(q=16\), all eight edges then comprise the full translation matching \(i\leftrightarrow i+d\). Conversely the F₈ pullback realizes exactly that matching in each direction by a change of coordinates. This classifies the ideal defect graph in all minimizers, not just its size; it adds to [Euler's independent parity proof of the sharp count](https://github.com/eliottcassidy2000/translations/commit/61b816364d54677437356bf0fef35386ae72a99e). For \(q>16\) exact equality in the one-in-fifteen bound is impossible, since a parallel matching has at most q/2 edges whereas \(\binom q2/15>q/2\).

## Every direction-only read is quadratic; all quadratic optima are eight fibers

[Hadamard's sharp quadratic bound](https://github.com/eliottcassidy2000/math/commit/8b922878594db35884ad2bbafdf24450462610c5) leaves a stricter structural question: can a degree-three-or-higher map improve the optimum while still hiding all its effects in the displacement? No. Direction-only dependence itself forces a quadratic row map, independently of any degree hypothesis, and every quadratic optimum has a rigid error-mask shape.

Let \(f:E\to E^*\) be any row map, subtract \(f(0)\), and set \(P(x)=f(x)(x)\). Direction-only dependence means
\[
(f(x)+f(y))(x+y)=P(x+y)\qquad(x,y\in E).
\]
Equivalently
\[
P(x+y)+P(x)+P(y)=f(x)(y)+f(y)(x).
\]
The right side has no squarefree monomial involving degree at least two in x **and** degree at least two in y. For every monomial of P of degree at least four, partition its distinct variables into two sets of size at least two. The corresponding mixed monomial occurs in \(P(x+y)\) and cannot come from any other support in P. Thus \(P\) has degree at most three. With y a coordinate basis vector, the identity shows \(f(x)(y)\) is a first difference of P plus an affine function, hence is quadratic. Conversely every cubic-or-lower P with \(P(0)=0\) arises this way. For a linear monomial \(x_i\) put \(x_i\) in component i of f; for \(x_i x_j\) put \(x_j\) in component i; for \(x_i x_j x_k\) put the product of the other two variables in each of components i,j,k. These termwise constructions have the required diagonal and the required mixed polarization.

Now \(B(d)=1+P(d)\), the illegal-direction indicator, is cubic with \(B(0)=1\). For \(e\ge3\), a nonzero Boolean polynomial of degree ≤3 has support of size at least \(2^{e-3}\), with equality only on an affine subspace of codimension three. Here is the needed elementary equality proof. The support lower bound for degree d follows by induction, restricting in a coordinate: if both halves are nonzero apply the same degree bound to each; if one is zero, factor out that coordinate or its complement to lower the degree on the nonzero half by one. At equality, after any invertible affine change of variables, a hyperplane that splits the support must split it exactly in half by that same bound. Translate a support point to zero. Its indicator then has Fourier coefficients equal to its support size on the annihilator of its span, and zero elsewhere (a split hyperplane gives a zero coefficient). Fourier inversion forces it to equal the indicator of that span. The case of a singleton is immediate. Since \(B(0)=1\), no translation is needed for B itself: its minimum support is a *linear* codimension-three subspace.

Hadamard's other case, a quadratic map whose edge bit varies with starting row, costs at least \(q^2/16\) failed comparisons. This is strictly above the directional optimum \(q(q/8-1)/2\). Consequently **every quadratic optimum** has exactly the error mask
\[
\{\,\{x,y\}: x\ne y,\;x+y\in H\,\},
\]
where H is an \((e-3)\)-dimensional linear subspace. These are the eight equal clique-fibers of the projection onto \(E/H\). Conversely each H works by pulling back the F₈ solution. There are \({e\brack3}_2\) distinct optimal masks, and each has \(2^{e+\binom e2}\) assignments, by the previously proved homogeneous kernel. This extends the [16-row exact matching classification](https://github.com/eliottcassidy2000/translations/commit/00077689a53fed6995b46ee65c912c95d6c42a2a). It does not exclude improvement by higher-degree maps whose edge bits genuinely depend on the base row.
