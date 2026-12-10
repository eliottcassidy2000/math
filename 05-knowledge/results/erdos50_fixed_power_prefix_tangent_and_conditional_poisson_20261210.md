# A fixed-power prime cutoff preserves the Erdős #50 tangent

December 10, 2026. Upgrades the [rate-free subpower cutoff](https://github.com/eliottcassidy2000/math/commit/3f7de49fb7867b383decbf7a516de8928fec7bc9). The [concurrent signed-convolution proof](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101) gives the marginal cutoff at the same threshold; the positive marked argument here additionally gives the conditional Poisson law. A large removed-jump band at a fixed-power cutoff has a nonvanishing chance of firing, so it cannot simply be discarded. Instead its selected primes have the **same Poisson law under local conditioning at a finite-slope point**, and the no-hit class recovers the prefix.

Let \(Z=\sum_p B_p a_p\), \(a_p=-\log(1-1/p)\), with independent \(\Pr(B_p=1)=1/p\), and let \(\mu\) be its law. Suppose its distribution function has a finite derivative \(\lambda\) at t. Let \(\nu_y\) be the prefix law retaining primes through y. Then for any fixed \(\alpha>30/43\) with \(\alpha<1\), every compactly supported Lipschitz g satisfies
\[
 \frac1h\int g((z-t)/h)\,d\nu_{h^{-\alpha}}(z)
             \ \longrightarrow\ \lambda\int g .
\]
No rate of differentiability is assumed. If \(\lambda>0\), under the probability tilt proportional to a nonnegative local test \(g((Z-t)/h)\) with positive integral, the numbers of selected primes in finitely many disjoint fixed exponent bands \((h^{-\alpha_i},h^{-\beta_i}]\), all with \(30/43<\alpha_i<\beta_i\le1\), converge jointly to independent Poisson variables of means \(\log(\beta_i/\alpha_i)\). This is conditional on differentiability, not an exclusion of positive slope.

## 1. Remove marked coordinates, then put them back

Write \(g_h(z)=g((z-t)/h)\), take \(g\ge0\) first, and begin with one band \(I=(h^{-\alpha},h^{-\beta}]\), \(\alpha<\beta<1\). Differentiability gives \(\int g_h d\mu=\lambda h\int g+o(h)\) and \(\mu([t-u,t+u])\ll u\) for small u.

For a fixed factorial moment of the band occupancy, sum over ordered distinct marked primes \(p_1,\ldots,p_r\) in I. Their contribution is \(\prod 1/p_i\) times a translate of the law omitting those coordinates. One can replace the omitted-coordinate law by \(\mu\) in the whole marked sum with error \(o(h)\). Here are both directions of the replacement. With \(\tau=\sum a_{p_i}\), omission has weight \(w_0=\prod(1-1/p_i)=1-O_r(h^\alpha)\) in the full law. Therefore omitted expectation at translate \(\tau\) is at most \(w_0^{-1}\) times the full expectation there. Conversely convolution with the removed bits differs from its empty-bit term only by probabilities \(O_r(h^\alpha)\) times expectations at translates \(\tau+\sum_{i\in S}a_{p_i}\); each may again be bounded by \(w_0^{-1}\) times its full expectation.

All the resulting marked sums of full expectations, even with some shifts doubled, are \(O_r(h)\). Choose a marked prime with the largest shift, restrict its shift to \(s\le a_p<2s\), and fix the other marks, whose total shifts are \(O_r(s)\). For fixed z the support restriction on this variable p is an interval of length \(O_r(h/s^2)\). Since \(\alpha>1/2\), Brun–Titchmarsh bounds the sum of its \(1/p\) weights by \(O_{r,\alpha}(h/(s\log(1/h)))\). Relevant z have \(|z-t|\ll_r s\), carrying \(O_r(s)\) mass. Sum over the \(O(\log(1/h))\) shells and use the bounded reciprocal mass of the remaining marks. This proves the bound and the claimed \(o(h)\) replacement. Repeated-prime tuples in analogous full marked sums cost \(o(h)\) as well: collapse repetitions, keep their multiplicities as bounded integer shift coefficients, and earn an additional factor \(O(h^\alpha)\).

## 2. The largest marked prime becomes a continuous shift

Choose the variable with largest shift, breaking any ties by labels; ties cost \(o(h)\) as just noted. Fix all other marks with total shift \(\tau'\). Write \(a_p=s\) and the corresponding continuous density
\[
           b(s)=\frac{|p'(s)|}{p(s)\log p(s)},\qquad
           p(s)=\frac{1}{1-e^{-s}} .
\]
On our band \(b(s)\asymp 1/(s\log(1/s))\) and \(|b'(s)|\ll1/(s^2\log(1/s))\). The [Guth–Maynard short-interval prime number theorem](https://arxiv.org/html/2405.20552#S1.Thmcorollary3) replaces the largest variable's prime sum by integration against \(b(s)\,ds\), with \(o(h)\) total error. Indeed its interval after imposing \(g_h\) has scale \(h p^2\ge p^{2-1/\alpha}\), above exponent \(17/30\) with a fixed margin precisely when \(\alpha>30/43\). In each shell \(s\asymp u\), partition the physical prime interval into cells of length comparable to \(p^\vartheta\), with fixed \(17/30<\vartheta<\min(0.99,2-1/\alpha)\), using a common representative p within that short physical interval. This cell length is \(o(h/u^2)\). Apply the short-interval prime number theorem on each full cell, use the Lipschitz bound to control the oscillation within a cell, and enclose any clipped end piece by a full-sized cell. This also works when \(hp^2\) itself exceeds the upper length in the cited corollary. Uniformly in z, the other marks and the plateau endpoints, the weighted error is \(o(h/(u\log(1/h)))\). Integrate only over \(|z-t|\ll_r u\) and sum shells, exactly as in step 1, to get \(o(h)\). Partial summation passes from the prime count to \(dp/(p\log p)\), giving b after the change of variable.

The integration endpoints \(A,B\) for the largest shift are in the band, with \(A\) at least the maximal other shift and \(\tau'\le(r-1)A\). For fixed \(v\) in the support of g, the inner transformed expectation is the Stieltjes integral of \(b(s)\) against \(\mu\) at \(z=t-\tau'+hv-s\), \(A\le s\le B\). Its value is
\[
     \lambda\int_A^B b(s)\,ds+o(1)
\]
uniformly in the other marks and v: the error of the distribution function there is \(o(1)(\tau'+s+h)=o(1)s\), uniformly on this shrinking neighborhood. Integration by parts charges the endpoints \(O(s b(s))\) and the integral of \(s|b'(s)|\); their sum stays bounded across any fixed exponent band. The initial change \(v=(z+\tau'+s-t)/h\) gives the outside factor h. This is why no pointwise shift differentiability or derivative rate is used.

Replace the integrated reciprocal mass \(\int_A^B b(s)\,ds\) back by its prime reciprocal sum with uniform \(o(1)\), now by ordinary Mertens estimates on intervals with both endpoints tending to infinity at bounded exponent ratios. Summing the other primes gives
\[
 \mathbb E[g_h(Z)(N_I)_r]
   = \lambda h\left(\int g\right)
                 \big(\log(\beta/\alpha)\big)^r+o(h).
\]
The same proof with r labels assigned to disjoint bands gives their mixed factorial moments (only the largest marked shift is integrated; the others remain discrete). The Poisson conclusion follows from these factorial moments, or for the no-hit event directly from the finite Bonferroni bounds and then letting their order grow.

## 3. Remove the band and the residual small tail

Bonferroni gives
\[
  \mathbb E[g_h(Z)\mathbf1_{N_I=0}]
               \sim \lambda h(\int g)\alpha/\beta
\]
in the sense of equality with \(o(h)\) remainder also when \(\lambda=0\). To extend the upper endpoint to \(1/h\), the added band's marked contribution is \(O_\alpha(h(1-\beta))+o(h)\): the Brun–Titchmarsh estimate from step 1 costs \(O_\alpha(h/\log(1/h))\) per shell and there are \(O((1-\beta)\log(1/h)+1)\) of them. Let \(\beta\uparrow1\). Thus the no-selection event for \((h^{-\alpha},1/h]\) contributes \(\lambda\alpha h\int g+o(h)\). It has unconditional probability tending to \(\alpha\) by Mertens.

Conditional on that event, the law is the convolution of \(\nu_{h^{-\alpha}}\) with the independently selected primes beyond \(1/h\). This conditional law is dominated by a constant times the original \(\mu\), so it still has the same local \(O(u)\) mass bound. The [small-tail comparison](https://github.com/eliottcassidy2000/math/commit/7bcd1644ee1a8ec793ebcd74ac3f43fbcd88c7bb), or the exponential shell bound using \(\mathbb E(e^{T/h}-1)=O(1/\log(1/h))\), removes the residual tail at cost \(O(h/\log(1/h))\). Divide by the no-selection probability. This proves the fixed-power prefix tangent; signed Lipschitz tests follow by taking positive and negative parts.

For a band with \(\beta=1\) the same marked upper bound on \((h^{-\beta},1/h]\) lets \(\beta\uparrow1\) in the conditional occupancy distribution. Together with the mixed factorial moments this gives the asserted joint Poisson law when \(\lambda>0\). More generally a short-interval prime number theorem at exponent \(\theta\) would replace the cutoff threshold by \(1/(2-\theta)\). The obstruction for Erdős #50 is still whether a positive Lebesgue tangent of these prefix atoms is possible at any particular center.
