# A uniform long-cycle envelope, including the near-balance crossover

**Proved.** For a marked \(C_m\)-homomorphic graph, m odd and at least five, let \(M_m(t)\) denote the largest asymptotic fraction of missing edges from its complete blow-up when bipartization needs at least \(tN^2\) deletions. Put \(s=\sqrt t\), \(R=1-ms\), for \(0\le t\le1/m^2\). Then
\[
 2sR+\frac{R^2}{4}
 \ \le\ M_m(t)\
 \le\ 2sR+\frac{R^2}{4}+\frac{R^2}{4(4m-9)}.
\]
Thus the explicit two-adjacent-fiber construction is relatively optimal within \(1/(4m-9)\), **uniformly in the threshold**, including arbitrarily close to balance. At \(t=(1-\epsilon)/m^2\), jointly \(m\to\infty\) and \(\epsilon\to0\) with no restrictions on their ratio,
\[
 M_m(t)=\left(\frac{\epsilon}{m}+\frac{\epsilon^2}{16}\right)
            [1+O(\epsilon+1/m)].
\]
In particular if \(m\epsilon\to c\in(0,\infty)\), then \(m^2M_m(t)\to c+c^2/16\). This sharpens [Ramanujan's long-cycle envelope](https://github.com/eliottcassidy2000/math/commit/9dcdbbc8ffb4fceec8ab5bb68da62793f9412a44) and covers the previously unresolved crossover \(m\epsilon=O(1)\). It does not identify the exact global optimizer at a given fixed m, or settle unrestricted Erdős #23.

## Exact use of the first-order quadratic at an arbitrary threshold

Let \(x_i\) be any feasible profile of fiber fractions. Each adjacent pair has at least \(tN^2\) edges, so \(x_ix_{i+1}\ge t\); the missing-edge fraction is at most \(\sum x_ix_{i+1}-mt\). Define a *signed* residual \(y_i=x_i-s\); we do not assume \(y_i\ge0\). Then \(\sum y_i=R\), and by AM–GM every \(y_i+y_{i+1}\ge0\). If \(R>0\), put
\[
 a_i=(y_i+y_{i+1})/(2R).
\]
This is exactly a simplex point, with no first-order approximation. Using \(B=(I+S)^{-1}\) for cyclic adjacent sums gives \(y=2R\,Ba\). Consequently
\[
 \begin{aligned}
 \sum_i x_ix_{i+1}-mt
  &=2sR+\sum_i y_i y_{i+1}\\
  &=2sR+R^2\bigl(2\|a\|^2-4\|Ba\|^2\bigr)
    =2sR+R^2 a^T H_m a .
 \end{aligned}
\]
The last quadratic is precisely [Fermat's all-order simplex optimum](https://github.com/eliottcassidy2000/math/commit/e4362c94028fa3d2d32b3473d96bf876b77bb142), with maximum \((m-2)/(4m-9)=1/4+1/[4(4m-9)]\). There is no need to pin the exact nonlinear active face: only the adjacent-sum consequence of feasibility was used. If \(R=0\), all adjacent sums are exactly \(2s\); odd cyclicity forces balance and missing mass zero.

The lower bound is Ramanujan's profile: all but two adjacent coordinates equal s and those two have \(s+R/2\). Its missing capacity is exactly \(2sR+R^2/4\). It is asymptotically realizable as a simple graph with each adjacent pair's edge mass tending to t, by slightly perturbing toward balance and using the uniform-cut sampling argument in the cited proof. The endpoints follow by continuity or the balanced/empty constructions.

Finally the bracket's width is at most \(1/(4m-9)\) times its lower endpoint (with equality in that ratio possible only when the linear term is absent). Since \(R=1-\sqrt{1-\epsilon}\), expanding \(2sR\) and \(R^2/4\) gives the crossover formula uniformly, even if \(\epsilon\ll1/m\). The result reuses the near-balanced quadratic *exactly* after a baseline subtraction; the residual's feasible set is larger than the true product-constrained set, accounting for the small remaining gap.
