# Two correction terms for the near-full wheel mark

The [near-full thinned-lattice profile](https://github.com/eliottcassidy2000/math/commit/14497d110b91cefdd5789a4144370da398d718b9) has one crossover when the deletion fraction meets the first wrapped-Gaussian harmonic, and another when deletion points occur at order-one physical intensity. Here are sharp next-order results on the first crossover and in the sparse-deletion regime between them. This concerns the **limiting** Bernoulli-thinned lattice profile, not a finite prime or endpoint error estimate.

For uniform \(u\in[0,1)\) let \(D_j\) be independent Bernoulli deletion marks of mean e, and put
\[
 G=a\sum_j\phi(a(j+u)),\quad Y=a\sum_jD_j\phi(a(j+u)),
 \quad \Delta=G-1,\quad w=e^{-2\pi^2/a^2}.
\]
Then the likelihood is \((G-Y)/(1-e)\). Poisson summation gives \(\Delta=2w\cos(2\pi u)+O(w^4)\) uniformly, and \(\mathbb EY=e\). Exactly,
\[
 (1-e)\mathrm{TV}=\frac{e+\mathbb E|e+\Delta|}{2}
       -\mathbb E\min((e+\Delta)_+,Y).                         \tag{1}
\]
The correction is the average clipped contribution of deleted sites.

## Sparse deletions between the crossovers

Assume \(w\ll e\ll a\), write \(t=e/a\), and take \(r\) with \(\phi(r)=t\). Then
\[
 (1-e)\mathrm{TV}
 =e-e\left[2tr+2\overline\Phi(r)
       +O\bigl(t^2r^2+(w/e)\,tr\bigr)\right].
\]
In particular \(e-\mathrm{TV}\sim 2e^2r/a\). If \(w/e=o(r^{-2})\), the \(2e\overline\Phi(r)\) term is also asymptotically resolved after keeping the displayed normalization. This is a uniform small-deletion calculation, not an invocation of the Poisson approximation with an unspecified error.

To prove it, first clip at e. For a fixed phase there are \(N_u=2r/a+O(1)\) sites with \(a\phi(a(j+u))\ge e\), each of which alone reaches the clipping threshold. Averaging \(N_u\) over u gives exactly \(2r/a\); the probability of one or more central deletions is therefore \(2tr+O(t^2r^2)\). The complementary exterior normalized mass is a sum of independent random terms each in [0,1]. Its conditional expectation is \(a\sum_{|a(j+u)|>r}\phi(a(j+u))\), at most \(2\overline\Phi(r)+2a\phi(r)=O(t/r+at)\), with mean exactly \(2\overline\Phi(r)\) over the phase. Clipping subtracts at most the sum of the products over distinct exterior terms: for numbers in [0,1] this follows by the two-term inclusion-exclusion bound for \(1-\prod_i(1-x_i)\). Independence bounds that error by half the square of the exterior mean. Conditioning on no central deletion costs at most the product of that mean and the central hit probability. Both errors are \(O(t^2r^2)\). Thus the normalized clipping cost at threshold e is \(2tr+2\overline\Phi(r)+O(t^2r^2)\).

Replacing e by \(e+\Delta\) changes the clipping quantity by at most a factor \(1+O(w/e)\), by the elementary multiplicative comparison of \(\min(x,Y)\) at neighboring positive x. Since \(e+\Delta>0\) and the mean of \(\Delta\) is zero, the first term on the right of (1) is e. The normalization contributes \(O(e^2)=o(e^2r/a)\) to the leading correction. When \(w/e=o(r^{-2})\), both displayed errors inside the bracket are \(o(t/r)\), using \(tr^3\to0\).

## At the first crossover, the next term is of order \(w^2/a^2\)

Suppose \(c_a=e/w\to c\in(0,\infty)\), and put
\[
 f(v)=\tfrac12\left(v+\int_0^1|v+2\cos(2\pi u)|\,du\right),
 \qquad I(c)=\int_0^1(c+2\cos(2\pi u))_+\,du.
\]
Then
\[
 \mathrm{TV}
 =w f(c_a)-4\pi c I(c)\frac{w^2}{a^2}
     +o(w^2/a^2).
\]
The leading term uses the **actual** ratio \(c_a\); replacing it with c without a rate would erase this next-order statement. The factor \(a^{-2}\) comes from a central radius of order \(1/a\), not just the spacing \(a\).

Fix a phase and let \(x=(e+\Delta)_+\). If \(x>0\) and \(\phi(r_x)=x/a\), the lower bound on the conditional clipping cost is \(x[1-(1-e)^{N_u(x)}]\), where \(N_u(x)=2r_x/a+O(1)\). The upper bound adds only the exterior mean \(O(x e[1+1/(a r_x)])\), by the same monotone Gaussian lattice-tail estimate. At phases with \(x/w\to c+2\cos(2\pi u)>0\), \(a r_x\to2\pi\) and \(e N_u(x)\to0\). Hence the clipping cost divided by \(e w/a^2\) tends to \(4\pi(c+2\cos(2\pi u))_+\). At phases with zero limiting positive part this ratio tends to zero: for \(x/w=v>0\) bounded, the upper bound is dominated by a constant times \(v[1+a\sqrt{\log^+(1/v)}]\), plus a vanishing tail of the same form. The bound is integrable uniformly over phases and goes to zero when \(v\to0\). Dominated convergence now gives the stated term. The \(O(w^4)\) in the wrapped Gaussian and the normalization \(1-e\) contribute only \(o(w^2/a^2)\) to (1).

The result separates [Poisson overlap corrections](https://github.com/eliottcassidy2000/math/commit/721b5a705836f66b2381251310300ef13a7c6f04) from the [one-surviving-lift lattice expansion](https://github.com/eliottcassidy2000/abstract-structures/commit/b61f3df159cd52445bc043b40f2b3c2bdc5157c3): here rare *deletions* are the effective points and clipping occurs after a phase-dependent harmonic shift. The [full unmarked profile](https://github.com/eliottcassidy2000/math/commit/4dda3256ccfe0e79e90325be57fc6301dd3da9ca) has no deterministic first harmonic.
