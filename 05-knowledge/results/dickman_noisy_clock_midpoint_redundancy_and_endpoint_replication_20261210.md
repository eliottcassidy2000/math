# Under uniform noise, midpoint views are redundant and endpoint repeats pay

2026-12-10. Computes and optimizes the [projected noise overlap](dickman_noisy_time_arrow_exact_geometric_constant_20261210.md). All results concern its leading low-noise constant, not the exact-view Diophantine exponent. Let \(L\) be the fixed span of the normalized marked times and let \(\lambda=\sigma/d\) in the polynomial-precision regime. Write the leading Bayes error as \(C\lambda^\theta\), with \(\kappa_\theta=e^{-\gamma\theta}/\Gamma(1+\theta)\).

## One interior view: the exact constant

For times \(0,s,L\), set \(r=\min(s,L-s)/L\). The coefficient is
\[
 C_3(s)=
 \frac{\kappa_\theta\,2^\theta L^{-\theta}}{(\theta+1)(\theta+2)(\theta+3)}
 \left[4+2\theta r-\{2(1-r)\}^{-\theta}\right].
\]
Thus the midpoint is **worst** for arrow detection and gives exactly the two-view constant. Moving the third view towards an endpoint strictly improves it, with infimum as a duplicate endpoint (or limit as the spacing from the endpoint tends to zero). At \(\theta=L=1\), the coefficient decreases from \(e^{-\gamma}/3\) at the midpoint to \(7e^{-\gamma}/24\) at either endpoint.

To see the geometry, use the projected-box superlevel parameter \(b\in[0,2]\). At height mark \(a\), put \(c=b-aL\), \(x=as\), \(y=a(L-s)\). If \(c<0\) there is no overlap. Otherwise its two-dimensional section has constraints
\[
 |v_1|\le c+y,\qquad |v_2|\le c,\qquad |v_2-v_1|\le c+x.
\]
For fixed \(v_2=u\) the permitted interval for \(v_1\) has length \(2(c+\min(x,y))-(|u|-|x-y|)_+\). Thus the section area is \(4c(c+\min(x,y))-(c-|x-y|)_+^2\). Integrating in \(b\) and multiplying by \(1/16\) gives
\[
 \mathcal B_s(a)=\frac1{16}\left[\frac43(2-aL)_+^3
    +2a\min(s,L-s)(2-aL)_+^2
    -\frac13(2-aL-a|2s-L|)_+^3\right].
\]
Integrate against \(\kappa_\theta\theta a^{\theta-1}da\) to obtain the beta integrals above. Strict monotonicity as the nearer endpoint distance increases follows either from the section formula or from the derivative of the bracket in \(C_3\): \(2\theta-\theta 2^{-\theta}(1-r)^{-\theta-1}>0\) for \(0\le r<1/2\).

## Any number of midpoint duplicates still adds no arrow information

In the limiting noisy experiment at fixed height parameter \(a\), use the signed endpoint difference and the midpoint readings minus the average of the two endpoints. Only the first coordinate has a forward versus reverse shift, of \(\mp aL\); all midpoint coordinates have the same mean in both explanations. Conditional on an endpoint noise difference \(D\), its endpoint noise mean \(M\) ranges over \([-1+|D|/2,1-|D|/2]\). The joint density with the midpoint contrasts \(u_j\) is proportional to the length of the intersection of that interval with all \(\{|M+u_j|\le1\}\). It decreases as \(|D|\) increases. Hence the sign of the endpoint difference alone always makes a Bayes-optimal choice, even given all midpoint marks. Keeping those marks cannot lower the leading error.

## Endpoint replication: midranges are an exact sufficient arrow decision

With \(r_0\) observations at the left endpoint and \(r_1\) at the right, let \(M_j\) denote the midrange of \(r_j\) independent uniforms on \([-1,1]\). The error coefficient is exactly
\[
 C(r_0,r_1)=\kappa_\theta L^{-\theta}\,
                  \mathbb E[(M_1-M_0)_+^\theta].
\]
In the translation-quotient observation model, the likelihood for a direction is proportional to two minus the span of the residual observations, truncated at zero. Within each group keep the extreme values, with half-ranges \(S_0,S_1\). The span of the union of the two group intervals is
\(\max(2S_0,\,2S_1,\,S_0+S_1+|\text{center separation}|)\).
The direction making the residual centers closer is therefore optimal (ties may also be assigned by this rule). This is just the sign of the observed difference of midranges. Its conditional error at height \(a\) is \(\Pr(M_1-M_0>aL)\) in one direction and the same by symmetry in the other. Integrating the tail against \(\kappa_\theta\theta a^{\theta-1}da\) proves the formula.

For \(n=r_0+r_1\to\infty\) after the low-noise limit, and \(r_0/n\to\beta\in(0,1)\), the endpoint coefficient is of order \(n^{-\theta}\). Its optimal leading constant among such splits is attained uniquely by \(\beta=1/2\):
\[
 C(r_0,r_1)\sim e^{-\gamma\theta}(\theta+2)2^{\theta-2}(nL)^{-\theta}
 \quad\text{for the balanced split}.
\]
Indeed \(r_jM_j\) tends to a unit-scale centered Laplace variable by the two independent exponential limits of the uniform endpoint order statistics. These limits have uniformly exponentially bounded tails, so moments converge. For limiting Laplace scales \(A=1/\beta\), \(B=1/(1-\beta)\), the positive \(\theta\)-moment of their independent sum is
\(\Gamma(1+\theta)(A^{\theta+2}-B^{\theta+2})/[2(A^2-B^2)]\), using the elementary two-Laplace convolution and continuity at \(A=B\). The quotient is \((\theta+2)/2\) times the integral of \((t A^2+(1-t)B^2)^{\theta/2}\) over \(0\le t\le1\). Weighted AM–GM and Jensen bound that integral below by \((AB)^{\theta/2}\ge2^\theta\), with strict inequality unless \(\beta=1/2\). This establishes the balanced optimum among endpoint allocations, not a global optimum over all multi-view clocks.
