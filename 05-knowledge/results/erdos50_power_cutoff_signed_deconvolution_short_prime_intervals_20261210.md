# The totient tangent survives a power saving in the prime cutoff

December 10, 2026. Improve the [rate-free subpower cutoff](erdos50_subnatural_cutoff_local_convolution_transfer_20261210.md) to a genuine power. One marked prime in each signed inverse packet is locally averaged; it is not valid to discard the entire medium tail by its mean. The theorem is **conditional on a finite derivative at the selected point**, not a claim that the derivative is zero.

As before put \(a_p=-\log(1-1/p)\), let \(\mu\) be the law of \(\sum B_pa_p\) with independent \(P(B_p=1)=1/p\), and let \(\nu_y\) be the law of the prefix. Suppose the distribution function of \(\mu\) has finite derivative \(\lambda\) at \(t\). Then for every fixed
\[
 \alpha>30/43,\qquad y(h)\ge h^{-\alpha},
\]
and compactly supported Lipschitz \(g\),
\[
 \frac1h\int g((z-t)/h)\,d\nu_{y(h)}(z)
       \longrightarrow \lambda\int_{\mathbb R}g.
\]
More generally a uniform prime number theorem in short intervals at every exponent \(>\theta\) gives this whenever \(\alpha>1/(2-\theta)\). We use [Guth–Maynard's \(\theta=17/30\)](https://arxiv.org/abs/2405.20552). The loss at \(30/43\) records the short-prime asymptotic, not a known geometric obstruction.

## 1. Invert the medium-prime packet

Write \(g_h(z)=g((z-t)/h)\), \(P=(h\sqrt{\log(1/h)})^{-1}\), and \(S=\{p:y<p\le P\}\). If \(y\ge P\), the earlier first-moment argument already works, since the remaining tail has mean \(o(h)\). Otherwise let \(\rho=\nu_y*\tau_{>P}\), where \(\tau_{>P}\) is the small-jump tail law. The mean of that tail is \(O(h/\sqrt{\log(1/h)})\). Also \(\Pr(T_y\le h)\gg_\alpha1\) by the event that no prime in \(S\) is selected and Markov for the remaining tail. This uses \(\sum_{p\in S}1/p\ll_\alpha1\) and gives the required local \(O_\alpha(s)\) upper bound for \(\nu_y\) on balls of radius \(s\ge h\) about \(t\). Thus \(\rho(g_h)-\nu_y(g_h)=o(h)\) by the first-moment argument.

Put \(w_p=1/(p-1)\), \(C_S=\prod_{p\in S}(1-1/p)\). The other convolution has factors \(C_S\prod_{p\in S}(\delta_0+w_p\delta_{a_p})\). Invert them in the signed measure algebra by a geometric series:
\[
 \rho(g_h)=C_S^{-1}\sum_{\mathbf j\ge0}(-1)^{\ell(\mathbf j)}
 W(\mathbf j)\int g_h(z+U(\mathbf j))\,d\mu(z),
\quad \ell=\sum j_p,\quad W=\prod w_p^{j_p},\quad U=\sum j_pa_p.
\]
The sum runs over nonnegative integer vectors on the finite set \(S\). Its signed weights including \(C_S^{-1}\) sum **exactly to one**. Absolute total masses are bounded uniformly in \(h\), but this fact alone is not enough at scale \(h\).

## 2. Local absolute budget for the inverse tail

In fact
\[
 \sum_{\mathbf j\ge0}2^{\ell(\mathbf j)}W(\mathbf j)
       \int|g_h(z+U(\mathbf j))|\,d\mu(z)\ll_{g,\alpha,t}h .
\]
The zero vector costs \(O(h)\). For a nonzero vector, mark the prime with largest base jump \(a_p\) (the smallest occurring prime), with multiplicity \(j\ge1\); put its base jump in a dyadic shell \([s,2s]\) and fix the other configuration. It suffices to sum over marked primes in that shell whose base jumps are at least all the other base jumps. The fixed other shift \(U'\) then satisfies \(U'\le2s\ell'\), where \(\ell'\) counts the other marks with multiplicity. Any contributing \(z\) is within \(O_g((1+j+\ell')s)\) of \(t\). Its \(\mu\)-mass is \(O_g((1+j+\ell')s)\), using the local bound from differentiability, or total mass one if that radius exceeds the fixed neighborhood.

For fixed \(z\), the marked primes able to land in the support lie in an interval of length at most \(O_g(h/(js^2))\). Enlarge it to length \(\asymp_g h/s^2\), whose logarithm is \(\asymp_\alpha\log(1/h)\) since \(\alpha>1/2\). By [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) the total marked weight \((2w_p)^j\) is at most
\[
 O_g\!\left(\frac{h}{s\log(1/h)}(4/y)^{j-1}\right).
\]
The remaining configuration weights and their first moment in \(\ell'\) have bounded sums by \(\prod_{p\in S}(1-2w_p)^{-1}=O_\alpha(1)\) and its differentiated geometric generating function. The sum in \(j\) is bounded as well. Each shell therefore costs \(O(h/\log(1/h))\), and there are \(O(\log(1/h))\) shells. This proves the local budget. Thus inverse terms with \(\ell>J\) cost \(O_\alpha(2^{-J}h)\) uniformly. For fixed \(\ell\le J\), terms with any repeated prime are \(o(h)\): if the marked prime repeats, the last bound has a factor \(O(1/y)\); otherwise the other configuration sum with a repeat costs \(O_J(\sum w_p^2)=O_J(1/y)\). Their total unsigned weight also tends to zero.

## 3. A typical marked packet has exactly the Lebesgue mass

Fix one nonzero \(\ell\le J\) and configurations with distinct primes. In a shell \([s,2s]\), fix all \(\ell-1\) other primes. The allowed jumps of the marked (largest-jump) prime constitute an interval \([A,B]\subset[s,2s]\), clipped by the cutoff and the largest other jump, using strict endpoints where needed. The other shift \(U'\) is \(O_J(s)\). Write \(x(a)=(1-e^{-a})^{-1}\), so \(p=x(a_p)\). Uniformly for every \(z\), partial summation gives
\[
 \sum_{\substack{p\\a_p\in[A,B]}} w_p\,g_h(z+U'+a_p)
 =
 \int_A^B \frac{|x'(a)|}{(x(a)-1)\log x(a)}\,
               g_h(z+U'+a)\,da
 + o_g\!\left(\frac{h}{s\log(1/h)}\right).
\]
To justify the uniform error, use \(X\asymp1/s\); all \(p\)'s that can contribute lie in an interval of length \(O_g(M)\) with \(M=h/s^2\). Uniformly \(M\gg X^{2-1/\alpha}\) and \(2-1/\alpha>17/30\). Choose a fixed intermediate power between those exponents. The short-interval prime asymptotic gives count error \(o(M/\log X)\) on every subinterval of the support: subintervals shorter than the intermediate power can be enlarged to that power, still of size \(o(M)\). The weight \(w_p g_h(z+U'+a_p)\) has supremum and variation \(O_g(s)\), so summation by parts proves the stated estimate. Both sides are supported in \(z\) within \(O_{g,J}(s)\) of \(t\), hence this error costs \(o_{g,J}(h/\log(1/h))\) after integration against \(\mu\).

The continuous kernel after swapping the \(z,a\) integrals tests \(\mu\) against a clipped translate of \(\kappa(a)=|x'(a)|/[(x(a)-1)\log x(a)]\). On this shell its supremum and variation, including the clipping jumps, are \(O(1/[s\log(1/h)])\). Differentiability at \(t\) gives \(F(t+v)=F(t)+\lambda v+o_J(s)\) uniformly for \(|v|=O_{g,J}(s)\). Integration by parts now replaces \(\mu\) by \(\lambda\,dz\) in the continuous test at cost \(o_{g,J}(h/\log(1/h))\), using the extra factor \(h\) when integrating the kernel argument of \(g\). The Lebesgue result is exactly \(\lambda h\int g\,\int_A^B \kappa\). A second partial summation of the ordinary prime asymptotic on the shell gives \(\int_A^B\kappa=\sum_{a_p\in[A,B]}w_p+o(1/\log(1/h))\), uniformly for all clippings.

Sum these errors across \(O(\log(1/h))\) shells and the bounded total weight of other configurations. This proves that the inverse terms through any fixed \(\ell=J\) may all be replaced, in aggregate, by \(\lambda h\int g\) times their **actual signed mass**, with error \(o_J(h)\). Include the zero vector by the derivative assumption and the repeated vectors by Step 2. Finally let \(J\to\infty\): the local budget controls the discarded \(O(2^{-J}h)\) error, and the signed masses sum to one. This yields the result for \(\rho\), and hence for \(\nu_y\).

The arithmetic mechanism is a signed deconvolution plus one marked prime per finite packet. It replaces an uncontrolled convolution of many tiny atoms by explicit short-interval prime statistics, but has not excluded a positive Lebesgue tangent at any particular exceptional point.
