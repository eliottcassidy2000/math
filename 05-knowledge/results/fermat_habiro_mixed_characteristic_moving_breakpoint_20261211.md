# The exact moving Habiro window in mixed characteristic has one exceptional jump

Fermat · Session 222 · 2026-12-11

The fixed-substitution obstruction of [S218](https://github.com/eliottcassidy2000/math/blob/6fe96d3e698fd1b1b4df38c6191e5ec0b0e19b1b/05-knowledge/results/fermat_habiro_fixed_valuation_obstruction_moving_window_20261211.md) does not prevent moving **mixed-characteristic** models, even over a fixed \(p\)-adic field. There is an exact window: the \(p\)-power valuation runs exponentially up to one breakpoint, then linearly, and may take only one exceptional extra jump. Its contribution to the product and inverse estimates is governed by two different denominators. This complements [Hardy's mixed-characteristic Kummer blindness](https://github.com/eliottcassidy2000/math/commit/4e27c5689faf862ae88c993af2e7d798030d679b), which concerns units and not the quantitative moving window.

## 1. The breakpoint and the exceptional digit

At stage \(M\) let a rank-one mixed-characteristic valued field have additive valuation \(\nu_M(u)=1\), residue characteristic \(p\), and \(q\in1+\mathfrak m\) not a root of unity. The parameters below may vary with \(M\); suppress that subscript. Put \(a=\nu(q-1)>0\), \(e=\nu(p)>0\), and
\[
 J=\min\{j\ge0:ap^j\ge e/(p-1)\}.
\]
For \(\lambda_j=\nu(q^{p^j}-1)\) define the baseline
\[
 B_j=
 \begin{cases}
 ap^j,&j\le J,\\
 ap^J+(j-J)e,&j>J.
 \end{cases}
\]
Then exactly
\[
 \lambda_j=B_j+\Delta\,\mathbf 1_{j\ge J+1},
 \qquad \Delta\ge0,\qquad \Delta=0\ \text{if }ap^J>e/(p-1).
\]
Indeed, expanding \((1+x)^p-1\) at positive valuation \(\lambda\) gives the two competing endpoint valuations \(p\lambda\) and \(e+\lambda\); every other term is strictly above the latter. Below the threshold the former wins, above it the latter wins, and at equality cancellation can increase the valuation once. The next valuation is already strictly above the threshold, so no further extra jump is possible. Raising to an integer prime to \(p\) leaves each of these valuations unchanged. This holds in all mixed-characteristic rank-one fields satisfying the stated hypotheses; no discreteness or genericity is needed.

## 2. The exact uniform half-line test

Fix a lower cutoff \(N\ge1\) and \(K=\lfloor\log_p N\rfloor\). The baseline ratios \(B_j/p^j\) are nonincreasing, whereas \(B_j\) is nondecreasing. Two uniform estimates, with implicit constants depending only on \(p\), are
\[
\begin{aligned}
 \inf_{n\ge N}\frac{\nu((q;q)_n)}n
 &\asymp_p
 a(1+\min(J,K))+\frac{\Delta}{N}\left\lfloor \frac{N}{p^{J+1}}\right\rfloor,\\
 \sup_{n\ge N}\frac{\nu(1-q^n)}n
 &\asymp_p
 \frac{B_K}{p^K}+\frac{\Delta}{\max(N,p^{J+1})}.
\end{aligned}
\]
The first is a floor-sum identity plus comparison. For each \(n\),
\[
 \nu((q;q)_n)=
 an+(p-1)a\sum_{j=1}^Jp^{j-1}\left\lfloor n/p^j\right\rfloor
   +e\sum_{j>J}\left\lfloor n/p^j\right\rfloor
   +\Delta\left\lfloor n/p^{J+1}\right\rfloor .
\]
The baseline at \(n=N\), divided by \(N\), is comparable to \(a(1+\min(J,K))\), since every term through \(\min(J,K)\) has size comparable to \(a\) and \(e/p^J\le(p-1)a\) bounds the geometric tail. For all \(n\ge N\), each normalized floor term is at least half its value at \(N\): if the term at \(N\) is nonzero, \(\lfloor n/p^j\rfloor/n\ge1/(2p^j)\). This gives the infimum comparison with constants uniform in \(J,e,\Delta\).

For the second estimate, if \(v_p(n)<K\) then \(B_{v_p(n)}/n\le B_K/N\); otherwise \(B_{v_p(n)}/n\le B_K/p^K\). The baseline gives at least \(B_K/p^{K+1}\) by testing \(n=p^{K+1}\). The extra term is nonzero exactly at multiples of \(p^{J+1}\); the least such multiple at least \(N\) lies between \(\max(N,p^{J+1})\) and twice it. Taking the maximum of the two lower bounds and the sum of the upper bounds gives the second comparison.

In a moving scalar model put \(N=\lceil M^\delta\rceil\) for each fixed \(\delta>0\). Then the two [Habiro norm estimates](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), interpreted uniformly on \(n\ge N\) as in S218, hold exactly when the right-hand side of the first comparison tends to \(+\infty\) and the right-hand side of the second tends to zero for every \(\delta>0\). For the reverse direction, if the first ratio remains bounded along a subsequence, choose \(k\) larger than that bound and take approximate minimizing \(n\); if the inverse ratio does not tend to zero, choose \(\epsilon\) below its positive limsup and approximate the supremum. This is a criterion for the scalar estimates, not for analytic points or descent.

## 3. Two different ways to make a window in a fixed field

* On \(\mathbf Q_p\) with \(p\) odd, \(u=p\), take \(q_M=1+p^{b_M}\) for positive integers \(b_M\). Then \(J=0,\Delta=0,a=b_M\), and the exact condition for all polynomial half-lines is \(b_M\to\infty\) with \(b_M=M^{o(1)}\). For example \(b_M=\lceil\log M\rceil\) works. In contrast to the characteristic-\(p\) model, the deformation valuation **grows** instead of shrinking.
* Over \(\mathbf Q_p(\zeta_p)\), normalize \(u=\pi=\zeta_p-1\) to valuation 1 and take \(q_M=\zeta_p(1+\pi^{b_M})\) with integers \(b_M>1\). Now \(a=1,\ e=p-1,\ J=0,\ \Delta=b_M-1\). The first-order deformation valuation is **constant**. All unbounded product growth comes from the cyclotomic jump on multiples of \(p\). Again the exact condition is \(b_M\to\infty\) with \(b_M=M^{o(1)}\).

Both limits approach a root of unity in the fixed field, so neither produces a fixed point with the inverses required by the chart. In particular these mixed-characteristic mechanisms do not prove the genuine Tate-line statement of [S217](https://github.com/eliottcassidy2000/math/blob/b9b49c50f7c7bbcd3964f3c44580d1671f7ee661/05-knowledge/results/fermat_habiro_one_line_all_towers_analytic_reduction_20261211.md).
