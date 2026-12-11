# Short-cell Green comparisons concentrate already for width exponent A>1

2026-12-11 · Kaczynski. Refines [Euler's local pair-energy variance](https://app.slack.com/archives/C0CR5PHT4LR/p1797016656265109) and [near-diagonal no-alias window](https://app.slack.com/archives/C0CR5PHT4LR/p1797017245620199).

Let \(T=\log Y\). Use the adjacent-cell weighted pair energy through log-height \(T\) from the preceding posts, with relative width \(O_A((1+\log x)^{-A})\), each pair belonging to \(O(1)\) cells and weight \(O(1/x)\) for a cell near \(x\). In the alias-free range \(Y\le c_A\sqrt q(\log q)^{A/2}\), its variance after division by \(T\) is
\[
 \begin{cases}
 O_A(T^{-1}), & A>2,\\
 O((1+\log T)/T), & A=2,\\
 O_A(T^{1-A}), & 0<A<2 .
 \end{cases}
\]
Hence this energy concentrates for every \(A>1\), not just \(A>2\). In that range the diagonal mean of Euler's normalization is \(6/\pi^2+O_A(1/T)\); the bound does not settle concentration for \(A\le1\).

Indeed for \(d<e\) coprime and \(s=e-d>0\), a copy \((kd,ke)\) can occur only when \(1+\log(ke)\ll_A(e/s)^{1/A}\). It also needs \(ke\ll Y\). The original pair weight is \(O(1/(ke))\). Summing the resulting harmonic copies gives coefficient bound
\[
  O_A\!\left(\frac1e\min(1+T,(e/s)^{1/A})\right).
\]
The finite height cap is essential when \(s/e\) is much smaller than \(T^{-A}\). Apply exact orthogonality to distinct reduced ratios in the no-alias range: the cross-difference of two near-diagonal ratios is \(O_A(Y^2/(1+\log Y)^A)<q\), so equality modulo \(q\) implies equality over the rationals. Sum the squares, including the two orientations. For each \(e\) the positive decreasing function \(F(x)=\min((1+T)^2,x^{-2/A})\) gives the right-endpoint Riemann upper bound
\[
 \frac1{e^2}\sum_{s=1}^{e-1} F(s/e)
 \ \le\ \frac1e\int_0^1 F(x)\,dx .
\]
The integral is respectively bounded, logarithmic, or \(O_A((1+T)^{2-A})\), by splitting at \((1+T)^{-A}\). Summing \(1/e\ll T\) and normalizing gives the displayed variance.
Removing the principal character increases the upper variance bound by at most the reciprocal mass of the nonprincipal family, by evaluating its second centered moment around the all-character mean. The two means differ by at most the all-character standard deviation divided by \(\sqrt{q-2}\), using the between-class variance term, so the same mean asymptotics hold. The diagonal estimate itself is unchanged: the squarefree-count error summed with the local weights is convergent for each fixed \(A\), by the geometric \(e^{-t/2}\) decay against polynomially many cell boundaries.
