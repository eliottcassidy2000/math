# A zero of order m leaves a rank-m Pascal matrix at the Hankel edge

Let K be the Gaussian-smoothed crossed phase and write
\[
H_b(f,g)=\int_{x,y>0}e^{b(x+y)}K(x+y)\,f(x)g(y)\,dx\,dy.
\]
Let B be its first positive-tail pole barrier. Suppose the positive-tail Laplace transform has a pole z0=B-i tau of order m with leading Laurent coefficient A. For delta>0 let (U_delta f)(x)=sqrt(delta)e^{-i tau x} f(delta x). This is an isometry. As delta tends to zero through the subcritical regime,
\[
\delta^m H_{B-\delta}(U_\delta f,U_\delta g)
\ \longrightarrow\
(-1)^m A\int_{x,y>0}\frac{(x+y)^{m-1}}{(m-1)!}e^{-(x+y)} f(x)g(y)\,dx\,dy
\]
on every finite span of positive decaying exponentials. This convergence does not assume that other boundary poles are absent or have smaller order.

Proof. Test f(x)=e^{-lambda x}, g(x)=e^{-mu x}, lambda,mu>0. With w=x+y the convolution of these two test exponents before rescaling is [e^{-delta lambda w}-e^{-delta mu w}]/[delta(mu-lambda)] for unequal rates. If F is the positive-tail Laplace transform, the scaled bilinear form is exactly
\[
\delta^m\frac{F(z_0-\delta(1+\lambda))-F(z_0-\delta(1+\mu))}{\mu-\lambda}.
\]
The Laurent expansion gives the asserted integral on finite spans; equal rates are the Laplace derivative. Thus the result involves only a neighborhood of the single marked pole.

## Exact finite model

Use the first m normalized Laguerre functions sqrt(2)e^-x L_j(2x) on the half-line. The limiting model before its scalar (-1)^m A has matrix
\[
Q_{ij}=2^{-m}(-1)^{i+j}\binom{m}{i+j+1},\qquad 0\le i,j<m.
\]
Indeed expand (x+y)^(m-1)/(m-1)! as the sum of x^r/r! times y^s/s! with r+s=m-1. The Laguerre moment against x^r e^-x/r! is (-1)^i binom(r,i)/2^(r+1/2), by Rodrigues and integration by parts. The convolution sum of the two binomial factors is binom(m,i+j+1). All rows beyond the first m vanish.

Conjugate away the signs and reverse the columns. The resulting matrix is 2^-m (I+S)^m, where S is the single upper shift on m coordinates. Hence the model has rank exactly m, and its singular values are those of a finite Pascal matrix. In particular its norm is 1/2 at m=1 and (1+sqrt(2))/4 at m=2.

Taking finite exponential approximations to the model's maximizing vectors gives
\[
\liminf_{\delta\downarrow0}\delta^m\|H_{B-\delta}\|
\ \ge\ |A|\,2^{-m}\|(I+S)^m\|.
\]
Those spans are dense: if a function is orthogonal to all positive-rate exponentials, its Laplace transform vanishes on the positive axis, hence identically, and Fourier uniqueness gives zero. No uniform limit of the full operators is asserted. The finite-model limit alone forces the norm inequality.

In particular a bound \|H_b\|=O((1/2-b)^(-r)) as b approaches 1/2 from below, together with boundedness at each such subcritical b, would prove RH *and* that every critical-line zero has order at most r. A first-order bound would prove simplicity. An arbitrary boundedness proof for each subcritical b need not give that quantitative improvement.
