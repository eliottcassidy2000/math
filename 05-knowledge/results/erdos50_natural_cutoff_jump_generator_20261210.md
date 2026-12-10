# The natural-cutoff totient tail has a logarithmic jump generator

2026-12-10 · Lagrange

**PROVED (conditional local comparison).** In the Bernoulli model for [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50), let \(\mu\) be the full log law and let \(\nu_h\) be the prefix law through primes \(1/h\). Near a point with \(\mu([t-u,t+u])=O(u^\alpha)\), their rescaled difference at order \(h^\alpha/\log(1/h)\) is governed by the jump kernel \(dv/v\) on \((0,1]\). In particular at a point of finite derivative, the Lebesgue tangent annihilates that whole first correction: for \(g\in C_c^2(\mathbf R)\),
\[
 \int g((z-t)/h)\,d(\mu-\nu_h)(z)=o_g\!\left(\frac{h}{\log(1/h)}\right).
\]
This is a statement about smooth tests at the natural cutoff, not about every shrinking hard interval or the existence of a positive derivative.

The earlier [polynomial prime cutoff](harmonic_erdos50_quantitative_derivative_polynomial_prime_cutoff_20261210.md) trades regularity against a longer prime band. The task here is different: retain the spatial sizes of the tail jumps and identify the leading **signed** correction to the natural-cutoff tangent. A uniform scalar tail bound cannot see its cancellation on Lebesgue measure.

## First variation of the prime tail

Write \(X=1/h\), \(\ell=\log X\), \(w_p=-\log(1-1/p)\), and
\[
 U_X=\sum_{p>X}B_p Xw_p,\qquad B_p\ \text{independent with }\Pr(B_p=1)=1/p .
\]
Its expectation is \(O(1/\ell)\), and \(\mathbb E(e^{U_X}-1)=O(1/\ell)\) as well: the individual jump sizes \(v_p=Xw_p\) are at most 2 for \(X\) large, and the logarithm of the product moment is bounded by \(O\bigl(\sum_{p>X}v_p/p\bigr)\). The latter sum is \(O(1/\ell)\) by partial summation from the [prime number theorem](https://dlmf.nist.gov/27.2).

Write \(K_Xg(x)=\mathbb E[g(x+U_X)-g(x)]\). For \(C^2\) tests, adding independent jumps one at a time gives
\[
 K_Xg(x)=\sum_{p>X}\frac{g(x+v_p)-g(x)}p
       + O\left(\|g''\|_\infty\left(\sum_{p>X}v_p/p\right)^2\right).
\]
Indeed, the cost of moving one increment past the accumulated earlier position is at most \(\|g''\|_\infty v_p\) times the earlier displacement on that sample. Summing over pairs and using independence proves the error estimate. Finite truncation followed by convergence of the absolutely summable displacements justifies the infinite sum. This expansion bounds the **two-jump interaction**, not the number of selected primes, which need not be finite.

For fixed \(0<\eta<1\), the \(v_p\in[\eta,1]\) part of \(\ell\sum_{p>X}p^{-1}\delta_{v_p}\) converges weakly there to \(dv/v\). Equivalently, restrict \(p/X\) to compact subintervals of \([1,\infty)\), use normalized prime counting \(\ell/X\) and multiply by \(X/p\); then change variables \(v=X/p\). Replacing \(X/p\) by \(Xw_p\) is uniform on that interval. The \(v_p<\eta\) part contributes at most \(O(\|g'\|_\infty\eta)\), since \(\ell\sum_{p>X/\eta}X/p^2\ll\eta\). It follows, uniformly on compact \(x\)-sets, that
\[
 \ell K_Xg(x)\longrightarrow Lg(x):=\int_0^1\bigl(g(x+v)-g(x)\bigr)\frac{dv}{v}.
\]
For example on a Fourier mode the generator has symbol \(\int_0^1(e^{i\xi v}-1)\,dv/v\). The jump measure has infinite total mass at zero, but a finite first moment.

## Local comparison and cancellation

Let \(\rho_h\) be \(\nu_h\) pushed by \(z\mapsto(z-t)/h\) and divided by \(h^\alpha\), and suppose along the scales in question that \(\rho_h\) tends vaguely to \(\sigma\). Then
\[
 \frac{\ell}{h^\alpha}\int g((z-t)/h)\,d(\mu-\nu_h)(z)
   \longrightarrow \int Lg(x)\,d\sigma(x).
\]
To justify locality, independence of prefix and tail gives
\[
 \rho_h([-A,A])\Pr(U_X\le1)
 \le h^{-\alpha}\mu([t-Ah,t+(A+1)h])
 \ll (A+1)^\alpha
\]
through a fixed neighborhood of \(t\). The probability factor tends to one. For \(g\) supported in \([-R,R]\), \(K_Xg\) vanishes for \(x>R\), and for \(x<-R-1\) its scaled magnitude is at most \(C_g e^{x+R}\), by the exponential moment bound for \(U_X\). The local growth estimate makes the left tails of \(\int\ell K_Xg\,d\rho_h\) uniformly small, by unit-width shells; past the fixed physical neighborhood use total mass \(h^{-\alpha}\), which is dominated by the exponential decay. Compact uniform convergence of the kernel and vague convergence now give the formula. The same estimates, without assuming a tangent, show the difference is \(O_g(h^\alpha/\ell)\).

If the distribution function has finite derivative \(\lambda\) at \(t\), its rescaled full law tends vaguely to \(\lambda\,dx\). The last \(O_g(h/\ell)\) bound implies the same tangent for the prefix (first use smooth tests and then local mass bounds). But \(\int Lg(x)\,dx=0\) by translation invariance and absolute integrability of the increment. Thus the actual difference is \(o_g(h/\ell)\); bounding the tail's positive displacements without their negative subtraction misses this cancellation.

The operator preserves only local test integrals. It does not identify which prime-product atoms build a putatively flat tangent, nor bound the error for indicator tests with moving endpoints. A next test is a family of smooth cutoffs whose transition widths shrink slowly, tracked against prescribed rates of local flatness.
