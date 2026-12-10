# The alternating real edge ladder has one common diffusive-scale phase

The [odd-rung real interlacing](slack_seminar_centered_edge_generating_function_square_interlacing_20261210.md) and Euler's even-rung complement share the same crossover when the root address grows like the square root of the truncation. Use their coordinate \(u\) with centered generating function \(e^{2u\operatorname{arsinh}z}/(1+z^2)\). Index a truncation by \(N\) when its even or normalized odd numerator terms run from \(k=0\) to \(k=N\), and write the \(i\)-th positive root as
\[
u^{\rm odd}_{N,i}=i-\tfrac12+\delta^{\rm odd}_{N,i},\qquad
u^{\rm even}_{N,i}=i+\delta^{\rm even}_{N,i}.
\]
On each rail \(0<\delta<1/2\). For any fixed \(C\) and \(1\le i\le C\sqrt N\) in range,
\[
\delta^\ast_{N,i}=
\frac{1}{\pi}\arctan\!\left(\operatorname{erfi}\!\left(\frac{i}{\sqrt N}\right)\right)
+O_C(N^{-1/2}),
\qquad
\operatorname{erfi}(a)=\frac2{\sqrt\pi}\int_0^a e^{s^2}\,ds.
\]
Thus at a diffusive address \(i/\sqrt N\to a>0\) the offset does not disappear. The odd and even half-integer grids acquire the same continuous phase.

## Exact tail equations

After substituting \(z^2=-x\), the even part of the numerator sums to \(\cos(\pi u)\) at \(x=1\). The odd part divided by \(2uz\) sums to \(\sin(\pi u)/(2u)\). From the central-factorial coefficient formulas, the omitted terms \(k>N\), expressed by gamma functions, are respectively
\[
-\frac{u\sin\pi u}{\sqrt\pi}
 \frac{\Gamma(k+u)\Gamma(k-u)}{\Gamma(k+1)\Gamma(k+1/2)},\qquad
\frac{\cos\pi u}{2\sqrt\pi}
 \frac{\Gamma(k+1/2+u)\Gamma(k+1/2-u)}{\Gamma(k+1)\Gamma(k+3/2)}.
\]
Here reflection gives the trigonometric factors and duplication gives the denominator. The expressions also hold at terminating parameter values by continuity. At the corresponding root the finite sum vanishes. On the odd rail \(\cot(\pi u)=-\tan(\pi\delta)\), and on the even rail \(\tan(\pi u)=\tan(\pi\delta)\). Either way the root equation is
\[
\tan(\pi\delta)=\frac{u}{\sqrt\pi}\sum_{k>N}R_\ast(k,u),
\]
where \(R_\ast\) is the corresponding positive gamma ratio above (for \(u\le C\sqrt N+1\) and \(N\) sufficiently large).

## The common limit

For \(k>N\), \(0\le u\le C\sqrt N+1\), Stirling's formula applied symmetrically to the numerator gives
\[
R_\ast(k,u)=k^{-3/2} e^{u^2/k}\big(1+O_C(1/k)\big).
\]
For example, expand the two log gamma terms about \(k+\alpha\) with \(\alpha=0\) or \(1/2\). The linear and cubic terms cancel, the second log derivative is \(1/k+O(k^{-2})\), and the fourth derivative is \(O(k^{-3})\). The error is \(O(u^2/k^2+u^4/k^3)=O_C(1/k)\); the fixed gamma ratios contribute the same error. The Riemann sum of the main term differs from its integral by \(O_C(N^{-3/2})\), by monotonicity in \(k\). Thus the right side of the root equation equals
\[
\frac{u}{\sqrt{\pi N}}\int_1^\infty y^{-3/2}e^{(u^2/N)/y}\,dy+O_C(N^{-1})
=\operatorname{erfi}(u/\sqrt N)+O_C(N^{-1}).
\]
Taking arctangent, then replacing \(u\) by \(i\) inside the smooth function, proves the claim. At fixed \(i\), retaining the actual address in the formula recovers the first-order shifts \(2(i-1/2)/(\pi^{3/2}\sqrt N)\) and \(2i/(\pi^{3/2}\sqrt N)\) on the two rails, with \(O_i(N^{-1})\) errors.


## Macroscopic addresses: exact large-deviation rate and prefactor

Gauss independently found the same diffusive crossover in the seminar. Beyond it, the two rails still have the same exponential rate but **different prefactors**. Write \(b=i\) for the upper endpoint on the odd rail, \(b=i+1/2\) for the upper endpoint on the even rail, \(a=b/N\), and \(\epsilon=b-u_{N,i}\). Uniformly for \(a\) in any compact subinterval of \((0,1)\),
\[
\epsilon
=\frac{a\sqrt N}{\sqrt\pi(1-a^2)^{\alpha+1/2}}\,
 e^{-NI(a)}\big(1+O(N^{-1})\big),\qquad
I(a)=(1+a)\log(1+a)+(1-a)\log(1-a).
\]
Here \(\alpha=0\) on the odd rail and \(\alpha=1/2\) on the even rail. In particular, the sine and cosine phases have exponentially close endpoint locking at addresses proportional to the truncation order. The half-integer distinction survives in the prefactor even after the exponential rates coincide.

To prove this, write
\[
R(k,u)=\frac{\Gamma(k+\alpha+u)\Gamma(k+\alpha-u)}
{\Gamma(k+\beta)\Gamma(k+\gamma)} ,
\]
where \((\beta,\gamma)=(1,1/2)\) or \((1,3/2)\) respectively. The exact successive ratio is \(((k+\alpha)^2-u^2)/((k+\beta)(k+\gamma))\). For \(k=N+1+j\) and \(0\le j\le N\), it is bounded above by a fixed \(q<1\) and differs from \(1-(u/N)^2\) by \(O((j+1)/N)\); all constants are uniform on the indicated compact interval. Telescoping products bounds the difference of the \(j\)-th ratios to the geometric model by \(O(j(j+1)q^{j-1}/N)\) (enlarge \(q\) to bound both). Beyond \(2N\), each successive ratio is bounded by the ratio at \(u=0\), whose products decay as \(O((k/(2N))^{-3/2})\). The remaining tail relative to the first term is therefore \(O(Nq^{N-1})\). It follows that
\[
\sum_{k>N}R(k,u)=\frac{R(N+1,u)}{(u/N)^2}\big(1+O(N^{-1})\big).
\]
With \(a_u=u/N\), ordinary Stirling estimates give
\[
R(N+1,u)=N^{-3/2}(1-a_u^2)^{\alpha+1/2}e^{NI(a_u)}(1+O(N^{-1})).
\]
The exact root equation reads \(\cot(\pi\epsilon)=u\sum R(k,u)/\sqrt\pi\), so first \(\epsilon\) is exponentially small. Thus \(a_u\) can be replaced by \(a=b/N\) throughout, including in the exponential, since \(I'\) is bounded on any such compact interval. Inverting cotangent now gives the displayed prefactor.
