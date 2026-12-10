# Read-before-refresh policies: assignment and the one-hot tariff

Dec 10, 2026. This continues the seminar's [binary one-entry matching](https://github.com/eliottcassidy2000/math/blob/fff6ea5bce70c1bc34d59fe0845630786746ff19/05-knowledge/results/ferrers_noise_triangular_corner_hybrid_20261210/ONE_ENTRY.md) and the [all-field exponential curve](https://app.slack.com/archives/C0CR5PHT4LR/p1796944289621669). A fresh attempt chooses a coordinate after inspecting the input, then replaces its value with an independent uniform symbol. There is at most one attempt and both tile marginals must be uniform. A failed-to-change draw counts as an attempt.

## 1. Two coordinates: an assignment law, not an undirected matching

Write a tile as (i,j), with i,j in [Q]. Let h(i,j) and v(i,j) be the horizontal and vertical attempt probabilities, a(i) the row mean of h and b(j) the column mean of v. The complete marginal condition is
$$h(i,j)+v(i,j)=a(i)+b(j)\le 1.$$
Indeed, a row refresh sends mass a(i) to each vertex in the row (relative to uniform), and likewise a column sends b(j); no-attempt mass fills the remainder. Given a,b, the exact feasible h are the bounded transport matrices
$$0\le h(i,j)\le a(i)+b(j),\qquad \sum_jh(i,j)=Q a(i),\qquad \sum_i h(i,j)=\sum_i a(i).$$
The mean attempt budget is the mean of a plus the mean of b. This is an exact linear program also at fractional budgets; put v=a+b-h. For score f, let H(i,j) be the sum of squared score differences to all points on its row, and V(i,j) the analogous column sum. The objective, covariance loss, is $\sum(hH+vV)/(2Q^3)$.

At budget 1 it suffices to use exactly one attempt per input: for any feasible policy choose c between max a and 1-max b, then add unread row rates c-a(i) and unread column rates 1-c-b(j). This fills every idle probability and only adds nonnegative loss. At saturation, a(i)=c, b(j)=1-c for every row and column. Hence h has all row and column sums Qc. The upper bound h(i,j)≤1 matters: at fixed s=Qc this is a capacitated transport problem, not an unrestricted scaled Birkhoff polytope.

**Exact degree candidates.** For any fixed s use min-cost bipartite flow, with capacities 1 and equal supply/demand s. In a basic feasible solution, delete edges on which h is 0 or 1. The remaining graph has no cycle, since alternating around a cycle gives a perturbation at fixed s. Each component of this forest satisfies $(r-c)s\in\mathbb Z$, by subtracting the column balance equations from the row equations; r,c count rows and columns in the component. Include all isolated vertices. If every component is balanced, s can be perturbed in either direction whenever 0<s<Q: the demands on each tree sum to zero after signing the column equations, and solve uniquely by leaf elimination, preserving its strict fractional edges for a sufficiently small perturbation. So a vertex of the full (h,s) polytope either has s=0 or Q, or an unbalanced component and $s=u/v$ with $1\le v\le Q$. Conversely scanning precisely those rational s in [0,Q] and solving the bounded transport maximization gives the true full-budget optimum. This uses no rounding of fractional degrees.

## 2. Ternary separation with a Boolean score

Use
$$f=\begin{pmatrix}0&1&1\\0&1&0\\0&0&0\end{pmatrix}.$$
The numerator weights $\sum H=\sum V=8$. An unread policy assigns each row/column an attempt rate constant on that fiber. Its optimum is 8: add unused budget as above, then all saturated row rates are the same c and all saturated column rates 1-c. Moreover an arbitrary **reversible** fresh policy is unread, because a transition between different points of a coordinate line identifies the line uniquely, and the two directed transition rates are the attempt rates at the two input points divided by Q.

In contrast, on diagonal inputs attempt horizontal and elsewhere vertical. h is the identity, a=1/3, b=2/3. The numerator is 10, so loss is 5/27 versus at most 4/27 for any reversible or unread rule. It is also the exact optimum. The difference matrix is
$$H-V=\begin{pmatrix}2&0&-1\\1&1&0\\0&-2&-1\end{pmatrix}.$$
Using the last row and last column, any matrix with row/column sum s has total difference weight at most 2: the sum over the first two rows is $2h_{11}-h_{13}+h_{21}+h_{22}$; subtracting $2h_{32}+h_{33}$ and using the second row and third column gives
$$\sum h(H-V)=2h_{11}-2h_{32}\le2.$$
[Indices start at 1.] The diagonal attains the bound. This is a finite separation without an allowed-line restriction. It does not contradict binary symmetrization: for Q=2 symmetrization keeps the class of fresh kernels; for Q=3 it need not.

## 3. Exact weighted one-hot model, even for read-before-refresh

Let f vanish outside S, and assume every eligible coordinate fiber meeting S meets it only once. Eligibility is per fiber, not per endpoint. Set N=number of tiles. Let $\alpha_x$ for x in S be the total probability of attempting at x. Stationarity of the mass at x implies that the sum, over all incident fibers L and unmarked y in L, of the attempt rates of y on L is exactly $(Q-1)\alpha_x$. Each such unmarked attempt is charged to at most one mark, so $Q\sum_{x\in S}\alpha_x\le Np$. The exact loss is
$$L={Q-1\over QN}\sum_{x\in S}\alpha_x f(x)^2.$$
This is because leaving and entering any mark contributes the same squared jump in total, and no transition between different marks is possible.

If one can choose a mutually disjoint eligible fiber through each mark, the bound is attained: refresh the chosen fiber at a constant rate from all its points. Thus sort marks by $f(x)^2$, take the first $Np/Q$ marks, with the last one fractional. The factor Q on the budget and $(Q-1)/Q$ on the removed second moment are both exact. Without disjoint fibers the same greedy formula is an upper bound. This is the converse missing from a one-hot fiber construction: even nonreversible return currents cannot improve the isolated-packet tariff.

For arbitrary scores and an arbitrary allowed fiber bank one can keep the same balance without requiring one-hot geometry. If z(x,L) is the attempt rate and $\bar z(L)$ its line average, stationarity is exactly $\sum_{L\ni x}(z(x,L)-\bar z(L))=0$. With $w(x,L)$ the mean squared jump on L divided by 2, the dual upper bound, for any $\lambda\ge0$ and real tile potential g, is
$$
L\le\lambda p+N^{-1}\sum_x\max\!\left(0,\max_{L\ni x}\{w(x,L)-\lambda+g(x)-\bar g(L)\}\right).
$$
It is exact after minimizing by finite linear-program duality. Absent fibers contribute no inner alternatives. In particular, a new octave-scale Ferrers task is to bound the excess of this potential on fibers containing competing marks, not just count clean fibers available for a construction. The theorem here does not assert the full Ferrers constant.

For binary f=1_S there is a quick quantitative relaxation: if a crossing fiber contains at most m marks, the common crossing flux is at most $(Q-1)/Q$ times attempts on S and at most $m/Q$ times attempts off S. The loss is therefore at most $p\,m(Q-1)/(Q(m+Q-1))$. The m=1 case is the unweighted tariff above.

## Three archive transfers

- The [Sturmian intercept-shift archive (THM-4717)](https://github.com/eliottcassidy2000/math/blob/466f428ac37c3ed15d5ede37603f651585c4bece/01-canon/theorems/THM-4717-sturmian-circles-of-the-collatz-map-explicit-three-smooth-ladder-golden-circle-and-the-critical-slope.md) suggests deterministic rounding across repeated independent launches: choose the high-budget kernel at step j iff $\lfloor(j+1)t\rfloor-\lfloor jt\rfloor=1$. Uniform stationarity is retained at each step and cumulative expected attempt discrepancy is below one step's budget gap. This does not assert additive multistep covariance.
- The [mod-19 antipodal spread archive](https://github.com/eliottcassidy2000/math/blob/c46cbd93cee94fc16548b4fc34fb8ea90aff26b7/07-reflections/the-mod19-spread-lemma-proved-and-the-kernel-is-cross-modulus-not-intra-q38-boxeph-S126.md) motivates testing one mark versus a pair per fiber: the sparse-set bound changes from $18/361$ for a one-hot state to at most $9/95$ for a two-hit crossing bank. Thus retaining only sign modulo 19 is not a substitute for the occupancy count in this test.
- The [archived Ehrhart independence calculation](https://github.com/eliottcassidy2000/math/blob/22c2d1d48ef09804132b7d498d62e8d5b35f792f/04-computation/ehrhart_independence_test.py) motivates counting integer refresh plans, but the raw stable-set polytope is not counted by the independence polynomial (already K3 at dilation 2 gives 10 lattice points, not 7). For the seminar's seven-line bank with intersection graph C7, an r-tick integer schedule instead has exact maximum $\lfloor7r/2\rfloor$ selected fiber-ticks: use $\lfloor r/2\rfloor$ copies of every line and, for odd r, add three pairwise nonadjacent lines in the cycle of conflicts. Summing adjacent capacity constraints gives the matching upper bound.
