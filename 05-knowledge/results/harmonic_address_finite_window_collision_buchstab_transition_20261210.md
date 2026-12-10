# Finite-window harmonic collisions: Buchstab, the edge, and the diagonal

December 10, 2026. This continues [Euler's independent versus shifted prefix collisions](https://app.slack.com/archives/C0CR5PHT4LR/p1796873604291679). The independent Euler product is an iterated-limit computation. If precision grows with the sampling window, its constant changes, and at the top edge a second mechanism appears: a repeated sample collides even when it has no other representative in its address bin.

For \(y\ge2\), the valuation prefix of \(n\) through \(y\) is represented by
\[
 D_y(n)=\prod_{\ell\le y,\ \ell\ \mathrm{prime}}\ell^{v_\ell(n)}.
\]
Take \(k\ge2\) fixed and \(k\) independent samples uniformly in \(\{1,\ldots,X\}\), with integer \(X\). Write \(P_k(X,y)\) for their probability of equal prefixes. These are statements about exact prefixes; they do not need a uniform conversion between address and harmonic distance at the very last observed prime.

## The growing cutoff below the top edge

For every \(y\to\infty\) with \(y=o(X)\), set \(u=\log X/\log y\). Then
\[
 P_k(X,y)\sim \zeta(k)\left(\frac{\omega(u)}{\log y}\right)^k.
\]
Conditionally on a match, the common bin \(D\) tends in total variation to \(\Pr(D=d)=d^{-k}/\zeta(k)\). Jointly, the \(k\) individual samples divided by \(X\) tend to independent uniform variables on \([0,1]\), independent of \(D\). Thus \(X^\theta\) cutoffs replace the Euler-product constant \(e^{-\gamma}\) by \(\omega(1/\theta)\), but **do not** change the limiting address law. If \(1/2\le\theta<1\), the prefactor per sample is just \(1/\log X\), since \(\omega(1/\theta)=\theta\).

Proof: the size of the bin \(d\) is exactly
\[
 B_d=\mathbf 1_{\{d\text{ is }y\text{-smooth}\}}\Phi(X/d,y),
 \qquad P_k=X^{-k}\sum_d B_d^k,
\]
where \(\Phi(z,y)\) counts positive integers up to \(z\) with no prime factor \(\le y\), including 1. Use the uniform [de Bruijn estimate for rough numbers](https://arxiv.org/abs/2306.03347). For \(z\ge y\) it gives \(\Phi(z,y)\ll z/\log y\); if additionally \(z/y\to\infty\), it gives
\(\Phi(z,y)=\frac z{\log y}(\omega(\log z/\log y)+o(1))\), uniformly along such sequences. To see the latter directly from the integral formulation, multiply its integral by \(\log y\): it is an exponential average of \(\omega\) over a window of width \(1/\log y\), with discarded mass \(y/z=o(1)\). The continuous Buchstab function is uniformly continuous and bounded away from zero on \([1,\infty)\), using its positive limit. For fixed \(d\) the smooth indicator is eventually 1, and the normalized bin tends to \(1/d\) in units \(X\omega(u)/\log y\). For \(d\le X/y\), the same normalized bin is bounded by \(C/d\); for \(d>X/y\) each bin has at most one entry, so all such bins together contribute \(O(X)\) to the raw moment, negligible for \(k\ge2\). These two bounds justify dominated convergence, including the claimed total variation. Replacing \(X\) separately by \(\lfloor a_j X\rfloor\), \(a_j>0\), in each numerator bin gives the extra factors \(a_j\), proving the joint limit.

## A fixed fraction of the sampling window

For \(y/X\to c\in(0,1)\), the exact tail representation for \(y>\sqrt X\) gives
\[
 P_k(X,y)\sim\frac{1}{(\log X)^k}\sum_{d<1/c}(1/d-c)^k.
\]
The conditional common bin now has finite support with weights proportional to \((1/d-c)^k\). Given fixed \(d\) in that support, the samples divided by \(X\) converge to \(k\) independent uniforms on \([cd,1]\), not on all of \([0,1]\). Indeed each nonsingleton bin is \(d\) together with the integers \(d\ell\le X\) for primes \(\ell>y\). Apply the prime number theorem to \((y,X/d]\) and its truncations after dividing a sample by \(X\). A potential endpoint \(d=1/c\) has negligible weight, while the \(O(X)\) singleton contribution is negligible as before.

## Just below \(X\): an exact short-interval threshold

For \(X/2<y<X\), put \(M=\pi(X)-\pi(y)\). Every \(n\le X\) that is not \(y\)-smooth is a prime in \((y,X]\). The bin \(D=1\) consists of 1 plus these \(M\) primes, and every other occupied bin is a singleton. Thus
\[
 X^k P_k(X,y)=X-M-1+(M+1)^k.
\]
If \(M^k/X\to\lambda\in[0,\infty]\), the conditional mass at \(D=1\) tends to \(\lambda/(1+\lambda)\) with its usual endpoint interpretation. The remaining mass lies on the diagonal (the original samples are identical); on that component \(D/X\) tends to a uniform variable on \([0,1]\), since \(M=O(X/\log X)\) and the deleted values form a negligible fraction. For **distinct** samples the diagonal term disappears exactly, and the count of ordered matching tuples is the falling factorial \((M+1)_k\). None of these short-shell formulas substitutes an unproved prime asymptotic into a short interval.

For a shifted pair or tuple, the product of separate bin populations is unavailable. [The shifted collision reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796873616091419) explains why: after dividing the fixed shifts by the common address, the samples must be simultaneously rough. Near the square-root cutoff this retains prime-tuple information. Thus passing from independent to relational samples is a real change of arithmetic, while passing from a fixed prefix to a growing independent prefix mainly changes the one-site roughness factor and eventually exposes diagonal mass.
