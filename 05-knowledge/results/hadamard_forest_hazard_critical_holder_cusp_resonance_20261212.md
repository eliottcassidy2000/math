# The critical Hölder cusp acquires a genuine time factor

Use the [forest hazard process](https://github.com/eliottcassidy2000/math/commit/9088c65704b26f1c4cc79119b5d8b431510021d9): between unit-rate jumps S grows by dS/dt=1-S, and each jump multiplies S by independent Beta(k,1). Let P_t be the semigroup and pi its Beta(k+1,1) stationary law. Put m=k/(k+1), lambda=2-m, and alpha_*=1-m. The first polynomial and essential Hölder rates collide at alpha_*.

**Critical observer.** For f(s)=(1-s)^alpha_* and mean stationary coordinate s_bar=(k+1)/(k+2), uniformly for s in [0,1],
\[
 P_t f(s)-\pi f
 =-C_k(s-\bar s)\,t\,e^{-\lambda t}+O_k(e^{-\lambda t}),
 \qquad
 C_k=\frac{\alpha_*m}{(k+1)\mathrm B(k+1,m+1)}>0.
\]
The time factor is real for a fixed physical observable: knowing only the coincident exponential rates would miss it.

## The derivative tilts the jump clock

With common jump times and multipliers, S_t(s)=B_t+R_t s where R_t=e^-t prod V_i. For f_alpha=(1-s)^alpha, beta=1-alpha in (0,1), differentiation for s<1 gives
\[
 \partial_s P_t f_\alpha(s)
   =-\alpha e^{-\lambda t}\,
      \widehat{\mathbb E}_s (1-\widehat S_t)^{-\beta}.
\]
The tilted law arises from weighting by R_t/E R_t: jumps now have rate m=E V and multiplier density size-biased by V, hence Beta(k+1,1). Differentiating under expectation for s<1 is valid from the no-jump lower bound 1-S_t>=e^-t(1-s).

For the new process the stationary distribution is Beta(k+2,m). This follows from the moment generator with rate m and multiplier Beta(k+1,1), or from the affine contraction and the beta moment recursion. Just after a tilted jump the stationary law is Beta(k+1,m+1), by multiplying its moments by those of the independent jump multiplier.

Set g_beta(r;s)=E_hat[(1-V* S_hat_r)^(-beta)], with an independent tilted multiplier V*. It tends uniformly and exponentially to
\[
 g_*=\frac{\mathrm B(k+1,m+1-\beta)}
                 {\mathrm B(k+1,m+1)}.
\]
For the uniform rate, the function x -> E[(1-V*x)^(-beta)] is bounded and Hölder of exponent 1-beta. Splitting the integral at 1-V=|x-y| bounds the difference by O(|x-y|^(1-beta)); common-noise coupling contracts state differences by at least e^-r. This also handles s arbitrarily close to 1.

## The last jump resolves the collision

Condition on the age v of the last tilted jump; its density on (0,t) is m e^(-mv), with remaining mass e^(-mt) on the no-jump case. Thus
\[
 \widehat{\mathbb E}_s (1-\widehat S_t)^{-\beta}
 = e^{(\beta-m)t}(1-s)^{-\beta}
 +m\int_0^t e^{(\beta-m)v}g_\beta(t-v;s)\,dv .
\]
At beta=m the integral is m g_* t+O(1). The remaining derivative term (1-s)^(-m) is integrable on [0,1]. Integrate from any s' to s and then average s' against pi to obtain the stated asymptotic, including the endpoints. The beta evaluation g_* at beta=m is 1/[(k+1)B(k+1,m+1)].

This last-jump formula also gives the noncritical cases. If beta<m, the tilted expectation converges to m g_*/(m-beta), and the linear polynomial rate e^-lambda t dominates. If beta>m, after division by exp((beta-m)t) the limit is
\[
 (1-s)^{-\beta}+m\int_0^\infty
       e^{-(\beta-m)r}g_\beta(r;s)\,dr;
\]
its integration in s gives the nonpolynomial e^(-(1+alpha)t) response. The critical time factor comes from the formerly integrable last-jump-age weight becoming exactly flat across a growing interval.
