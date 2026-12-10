# Clebsch relative content: the product height has a logarithmic tail

For a pair of distinct line quintets of matched norm, let \(G_1,G_2\) be their leg gcds, \(g=(G_1,G_2)\), \(U=G_1/g,\ V=G_2/g\), and \(H=UV\). All probabilities below are in the limiting collision law (first send the box or radial cutoff to infinity). The [joint content calculation](gauss_pollock_clebsch_joint_content_law_20261210.md) gives
\[
 {\mathbb P}(U=u,V=v)=Z\,W(u,v)/(uv)^2,\qquad
 W(u,v)=\boldsymbol 1_{(u,v)=1}f(u)f(v),\qquad Z={\mathbb P}(U=V=1).
\]
Here \(f\) is multiplicative, \(f(p^k)=w_p=2(p+1)/(p+3)\) for every \(k\ge1\) at split primes, and is zero on other prime powers. Equivalently \(Z=D\zeta(2)\) in the notation of the joint content calculation.

**Theorem.** Put \(\chi=\chi_4,\ c=L(1,\chi)=\pi/4,\ c_0=\gamma c+L'(1,\chi)\), and define
\[
 E(s)= (1-2^{-s})^2
 \prod_{p\equiv3(4)}(1-p^{-2s})^2
 \prod_{p\equiv1(4)}(1-p^{-s})^4
                \left(1+\frac{2w_p p^{-s}}{1-p^{-s}}\right).
\]
This product and its Dirichlet coefficients converge absolutely for \(\Re s>1/2\).
Set \(C=c^2E(1)>0\) and \(B=(2cc_0-c^2)E(1)+c^2E'(1)\). Then
\[
 {\mathbb P}(H>T)=\frac{Z}{T}\big[C\log T+B+2C\big]+O(T^{-5/4}).
\]
Moreover, conditional on \(H>T\),
\[
  \frac{\log U}{\log H}\Longrightarrow \mathrm{Unif}[0,1].
\]
In joint convergence, \(H/T\) has survival \(1/y\), \(y\ge1\), independently of this uniform variable. Neither statement needs a new geometric angular estimate: all box geometry enters in the limiting joint content law. This height is the product of the two coprime contents, not the ratio; it has an extra logarithm compared with the one-sided ratio tail. In particular the conditional limit of \(\log(U/V)/\log H\) is uniform on \([-1,1]\), and the two-sided product moment of order \(s\ge0\) exists exactly when \(s<1\).

The leading tail and the marginal uniform limit were also obtained independently in [Gauss's concurrent analysis](gauss_clebsch_relative_content_uniform_log_split_20261210.md). The new parts here are the second tail coefficient with its power error, the joint Pareto limit, and the nonzero-product lower bound below.

## Proof

Define \(a(n)=\sum_{d\mid n}\chi(d)\ge0\). Dirichlet's hyperbola decomposition at \(\sqrt x\), using \(\sum_{n\le y}\chi(n)=O(1)\), gives \(\sum_{n\le x}a(n)=cx+O(\sqrt x)\). In the short \(\chi\)-variable part complete \(\sum_{d\le\sqrt x}\chi(d)/d\) with error \(O(x^{-1/2})\); in the other part and overlap use bounded \(\chi\)-sums. Partial summation gives \(\sum_{n\le x}a(n)/n=c\log x+c_0+O(x^{-1/2})\), with constant equal to the finite term of \(\zeta(s)L(s,\chi)\) at 1 by Abel integration. A second hyperbola decomposition at \(\sqrt x\) gives
\[
 \sum_{mn\le x}a(m)a(n)=c^2x\log x+(2cc_0-c^2)x+O(x^{3/4}).
\]
Indeed the inner error is \(O(\sqrt x\sum_{m\le\sqrt x}a(m)/\sqrt m)=O(x^{3/4})\), and the overlap square is \(c^2x+O(x^{3/4})\).

Coprimality permits a split prime to occur in only one coordinate. Thus the Dirichlet series of \(N(x)=\sum_{uv\le x}W(u,v)\) is \(\zeta(s)^2 L(s,\chi)^2 E(s)\). At split primes the linear coefficient of the correcting factor is \(2w_p-4=O(1/p)\). At inert primes it vanishes. All higher terms are bounded by a geometric series, giving the claimed coefficient convergence. Convolving the preceding hyperbola asymptotic with the coefficients of \(E\) yields
\(N(x)=Cx\log x+Bx+O(x^{3/4})\).
The extended main-term tails are \(O(x^{3/4})\), using the absolute coefficient sum with any exponent strictly between \(1/2\) and \(3/4\) to absorb the logarithm. The weighted tail is
\(Z[-N(T)/T^2+2\int_T^\infty N(t)t^{-3}\,dt]\), which gives the formula.

For the split law, use the two-variable correction \(E_2(s,t)\) in
\[
 \sum_{u,v}W(u,v)u^{-s}v^{-t}
  =\zeta(s)L(s,\chi)\zeta(t)L(t,\chi)E_2(s,t).
\]
Explicitly its local factor is \(P_p(x)P_p(y)\) times
\(1+w_p x/(1-x)+w_p y/(1-y)\) at split primes, and just \(P_p(x)P_p(y)\) otherwise, where \(P_p(x)=(1-x)(1-\chi(p)x)\), \(x=p^{-s}\), \(y=p^{-t}\). Its coefficients \(e(d,e)\) are absolutely summable with weight \(d^{-\sigma}e^{-\sigma}\) for every \(\sigma>1/2\): the only possible linear terms are \(O(1/p)\) and all remaining terms are of total degree at least two. In particular \(E_2(1,1)=E(1)\).

For fixed \(0<\theta<1\), the base restricted hyperbola sum is
\[
 \sum_{mn\le x,\ m\le x^\theta}a(m)a(n)
 = c^2\theta x\log x+O\big(x+x^{(1+\theta)/2}\big)
\]
by summing the inner asymptotic. On convolution by a fixed \((d,e)\), the new total threshold is \(x/(de)\), while the first-coordinate threshold becomes \(x^\theta/d\); the ratio of their logs tends to \(\theta\), so squeeze between exponents \(\theta\pm\epsilon\). Unrestricted hyperbola counts dominate the normalized convolution summands by \(O(|e(d,e)|/(de))\). Thus
\(\sum_{uv\le x,u\le x^\theta}W(u,v)\sim C\theta x\log x\).
To replace \(u\le x^\theta\) by \(u\le(uv)^\theta\), discard \(uv\le x^{1-\epsilon}\) using the total bound and squeeze with exponents \(\theta(1-\epsilon),\theta\). After partial summation, the mass above \(Ty\) under this angular restriction is asymptotic to \(ZC\theta\log(Ty)/(Ty)\). Dividing by the full mass above \(T\) proves the joint convergence.

### Separate nonzero-product inner-band extension

For the forced-outlier regime, Euler's positive equal-norm/equal-product pattern
\((A,5B,4C)\) versus \((2A,2B,5C)\), \(A^2+3C^2=7B^2\), gives the rigorous lower bound \(\gg R U_0\log U_0\) for Hadamard coordinate budget \(U_0\to\infty\) and \(U_0\le c_*R^{2/3}\) for sufficiently small absolute \(c_*\). This is a lower bound, not a proposed true order of the full nonzero-product sector.

Indeed the rational secant of slope \(m/n\) through \((A/B,C/B)=(1/2,3/2)\) gives
\[
 (A,B,C)=(3m^2-18mn-n^2,\ 2(n^2+3m^2),\ 3n^2-2mn-9m^2).
\]
Choose a small fixed open slope interval about the tangent \(-1/9\) so the coordinates are positive and two absolute-coordinate multisets remain different; this holds at the tangent by the explicit original witness. Each dyadic denominator band \([N,2N)\) contributes \(\gg N^2\) coprime parameter pairs, by Möbius inversion in a fixed planar sector (main area times \(1/\zeta(2)\), error \(O(N\log N)\)). Distinct slopes give distinct projective conic points. Representatives have size \(O(N^2)\), so each gives \(\gg U_0/N^2\) dilates when \(N^2\le c U_0\). Summing dyadically gives \(\gg U_0\log U_0\); passage to unordered Hadamard clusters has bounded multiplicity, since a given ordered quartet determines its three Hadamard coordinates and only 24 orders are possible.

Use any outlier in \([0.9R,R]\) divisible by 4. Multiply the Hadamard coordinates by 4 before dividing by 4 in the quartet formula, and translate the quartet center to minus one quarter of the outlier. Each centered quintet has square norm \(5M^2/4+O(U_0^2)\) in \([R^2,2R^2]\) for large \(R\); its normalized cubic deficit is \(O(U_0^2/R^2)\) by Taylor expansion at the extreme, and lies in the forced-outlier band by taking \(c_*\) small. The outlier is unambiguously the unique large positive entry. This upgrades the single nonzero-product example to a growing family while leaving the unrestricted nonzero-product count open.

### Exact dictionary with the Gaussian rotation coordinates

In the [square-box second-term parametrization](https://github.com/eliottcassidy2000/math/commit/bb1cf4f8f6ce412591f708bd94e0f6db94bc91ba) let \(z=\beta w,\ z'=\alpha w\), with \(\alpha,\beta\) coprime Gaussian integers of equal norm \(D\); \(\beta\) is associated to \(\overline{\alpha}\). Decompose \(w=g_0 w_0\) by ordinary integer content. Then \(g=g_0\) and
\[
                   H=\gcd(D,N(w_0)).
\]
At a split prime, orient the Gaussian factor so \(\alpha\) has exponent \(k\ge0\) at \(\pi\) and zero at \(\bar\pi\); \(\beta\) has the opposite exponents. Write the exponents of \(w\) as \(i,j\). The two contents have exponents \(\min(i,j+k)\) and \(\min(i+k,j)\), so their common exponent is \(\min(i,j)\), and their absolute difference is \(\min(k,|i-j|)\). The signed difference of the first minus the second is the clipped value of \(i-j\) in \([-k,k]\). At inert and ramified primes the coprime equal-norm factors have zero exponent and both contents are those of \(w\). This proves the dictionary. In particular \(H\le\min(D,N(w_0))\le\sqrt{N(z)}/g\); the finite-height mismatch uses overlap of the two multiplicative factors in Shannon's hyperbola cut, not a new independent mark.
