# Two restart probes distinguish heavy-tailed Thorin rates, including the critical index one

Use the [Volterra identity](https://github.com/eliottcassidy2000/math/commit/5ba482a50cfefd5f1bfb0fc224c391f756cdd3ce) for a finite Thorin rate measure of mass A>0 with integrable absolute log-rate. Suppose two distinct positive exact Laplace restart probes pass on the same strictly decreasing read. Then the rate measure is concentrated at one rate if its normalized rate law has finite variance. If the rate law instead has a regularly varying right tail of any index -alpha with 0<alpha<2, two probes cannot pass. In particular scarcity of rate moments is not by itself a way to evade two tests, and the critical alpha=1 has an entropy read in place of a tail amplitude.

## The common identity the two probes must satisfy

If Theta is a normalized Thorin rate, let R_t be its Dirichlet mean of concentration t, and L_t(x)=E exp(-xR_t). The [Dirichlet transform identity](https://arxiv.org/abs/0708.3932) gives the time-c total density
\[
 f_c(x)=K_c\,x^{cA-1}L_{cA}(x).
\]
For example, Laplace-transforming the right side gives Gamma(cA) times the generalized Stieltjes transform of R_(cA); the constant K_c is fixed by integrating log Theta against the Thorin measure.

A passed q probe says f_c/f_1 is proportional to exp(-qg) with c=1/E exp(-qU)>1. Distinct q yield distinct c. Comparing the log x terms of the two probes at x down to zero forces the q-ratio to equal the ratio of c-1. Subtracting this common log x term and constants (L_t(0)=1), one obtains the necessary identity that the two secant functions
\[
 \frac{\log L_{cA}(x)-\log L_A(x)}{c-1}
\]
agree for every x. In the finite variance case their quadratic coefficients are proportional to (1/(1+cA)-1/(1+A))/(c-1), which is strictly monotone in c unless the rate variance vanishes.

## Noncritical tail indices

Use the size-biased representation R_t=sum W_i Theta_i with iid rate marks independent of the GEM(t) weights. For any p>0,
\[
 C_p(t)=E\sum_i W_i^p=\frac{\Gamma(t+1)\Gamma(p)}{\Gamma(t+p)} .
\]
The beta stick law gives this directly by a geometric series, and the sum of powers has finite second moment: apply Minkowski using the same geometric calculation at power 2p.

Write Pr(Theta>y)=y^-alpha ell(y) with ell slowly varying. For alpha<1 the rate log Laplace transform has leading term -K_alpha x^alpha ell(1/x); for 1<alpha<2 it is -mu*x + K_alpha x^alpha ell(1/x)+o(x^alpha ell(1/x)), with K_alpha>0. These follow by integrating the tail against e^-xy in the first case and (1-e^-xy) in the centered second case, then changing variables. Conditioning on the weights and summing the log transforms multiplies the non-linear term by C_alpha(t); the linear mean term, when present, is unchanged. To justify averaging, Potter bounds dominate the normalized error terms by constant multiples of sum W_i^(alpha-eta), for small eta>0. That sum has a finite second moment, so replacing the average of the exponential by its linear expansion has negligible second-order error (the centered exponent is also bounded above by mu*x in the finite-mean case).

For alpha>1,
\[
 C_\alpha(t)=(\alpha-1)\int_0^1 v^t(1-v)^{\alpha-2}\,dv
\]
is strictly convex. For alpha<1,
\[
 C_\alpha(t)-1=(1-\alpha)\int_0^1
                             (1-v^t)(1-v)^{\alpha-2}\,dv
\]
is strictly concave, by the beta integral and subtraction at t=0. Thus after the common mean terms cancel, the two required secants of C_alpha are unequal.

## The critical tail index is detected by weight entropy

For alpha=1, put J(x)=integral exp(-xy)Pr(Theta>y)dy. Its leading contribution to log L_t(x) is -xJ(x), the same for every concentration. But for each fixed 0<w<=1,
\[
 \frac{J(xw)-J(x)}{\ell(1/x)}\longrightarrow \log(1/w).
\]
In fact substitute z=xy; the limit integral is integral of (exp(-wz)-exp(-z))/z. Potter bounds dominate the ratio by C_eta(1+w^-eta) for any sufficiently small eta>0, allowing the sum weighted by W_i. The tiny range z=O(x) contributes O(x/ell(1/x)) and does not affect the bound or limit.

Using 1-E exp(-x Theta)=xJ(x) and then taking the logarithm of the weight product now gives
\[
 \log L_t(x)=-xJ(x)-
 x\ell(1/x)\left[\psi(t+1)+\gamma\right]
 +o(x\ell(1/x)).
\]
Here psi is the digamma function. The bracket is the expected weight entropy E sum W_i log(1/W_i), by differentiating C_p(t) at p=1. The error in replacing log(1-d) by -d and then averaging the product is negligible: 1-E exp(-xw Theta) is O((xw)^(1-eta)), and the necessary sums of weight powers have bounded second moments, giving error O(x^(2-2eta))=o(x ell(1/x)). No assertion about finiteness of the mean rate is required.

Finally the entropy bracket equals integral_0^1 (1-v^t)/(1-v)dv, a strictly concave function of t. Its two secants are unequal, again contradicting the restart requirement. Thus the variance test, the tail-amplitude test, and the entropy test are three reads of the same failure to share an exact clock. This does not yet rule out two passed probes for every irregular infinite-variance Thorin rate law.
