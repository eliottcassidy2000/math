# Split-prime Pascal rows: isolate the exact square atom

**Proved.** For each number field, removing all higher prime powers from the pole-cleared spectral Pascal row changes its reading by a single explicit atom at the central endpoint plus a fixed absolutely continuous signed measure. This correction is unconditional. It improves the previous [\(O(N)\) error](../grh_split_prime_pascal_escape_20261209.md) to a uniform \(O(1)\) in row order for each field. Its mass has a direct relational description: the square atom counts unordered-pair orbits admitting reversal. For the cubic standard factor \(\zeta_{\mathbf Q(\sqrt[3]2)}/\zeta\) the unnormalized atom has weight \(1/4\). This is not an unconditional boundedness estimate for the whole prime row and does not prove GRH.

**Breadth-first inheritance.** The [split-prime sign](../grh_split_prime_one_sided_conductor_20261209/README.md) treats omitted powers as a generic square-size bias; the [Klein late-prime marker](../klein_late_prime_dedekind_marker_20261208.md) isolates the mean of \(\chi(g^2)\) under a different test. The [prime cutoff/TV obstruction](../grh_overnight_prime_truncation_tv_20261209/README.md) separates absolutely continuous approximations from actual zero atoms. The present calculation identifies the exact square atom and the absolutely continuous **difference** between the genuinely untruncated first-prime row and the completed row; it does not interchange a prime cutoff with the infinite-order limit. The [signed two-clock criterion](../collatz_two_clock_signed_artin_floor_20261208.md) is the related sign-sensitive Artin approach.

## 1. The two-point orbit identity

Let \(X\) be the embeddings of \(K\) in its Galois closure, \(d=|X|\), and \(P\) its permutation character. Put \(X_{(2)}=\{(x,y):x\ne y\}\) and \(X_{\{2\}}=\{\{x,y\}:x\ne y\}\); the corresponding étale algebras over \(\mathbf Q\) are \(O\) and \(U\), respectively (one field per orbit, nontransitive actions allowed). At every group element,
\[
 P(g^2)=P(g)+2P_{X_{\{2\}}}(g)-P_{X_{(2)}}(g).
 \tag{1}
\]
Indeed the fixed unordered pairs split into pairs of fixed points and genuine two-cycles, while fixed ordered pairs count exactly twice the first of those. Thus \(\psi^2 P=P+2P_U-P_O\), an **integral** permutation identity, not a Brauer expansion over larger subgroups. Its trivial multiplicity is
\[
 \nu_K=1+2\,\#(G\backslash X_{\{2\}})-\#(G\backslash X_{(2)})
      =1+\#\{\text{unordered pair orbits admitting reversal}\}.
 \tag{2}
\]
Each unordered orbit has one ordered orbit above it iff a group element reverses a representative pair; otherwise it has two. For a regular Galois action \(\nu_K=\#\{g:g^2=1\}\); a reversible orbit is indexed by a nonidentity involution. For the natural cubic \(S_3\) action, \(U=K,\ O\) is the Galois closure, and \(\nu_K=2\). Removing the trivial constituent leaves \(\nu_A=1\). Equivalently for the standard character \(\chi\), \(\psi^2\chi=1+\chi-\mathrm{sgn}\), exact on the three conjugacy classes.

For \(\Re s>1\), write \(E(s)=-\zeta'_K/\zeta_K(s)-\sum_p r_K(p)\log p\,p^{-s}\). The Euler term with exponent two equals \(P(g^2)\log p\,p^{-2s}\) away from ramification, since a cycle contributes its length precisely when its length divides two. The terms with exponent at least three converge absolutely as far as \(\Re s>1/3\); the higher powers in the logarithmic derivative of the companion at \(2s\) start at exponent four. The finitely many local differences at ramified primes are also analytic throughout a neighborhood of \(\Re s\ge1/2\). Therefore
\[
 E(s)= -\frac{d}{dv}\log B_K(v)\big|_{v=2s}+R(s),\qquad
 B_K(v)=\frac{\zeta_K(v)\zeta_U(v)^2}{\zeta_O(v)} ,
 \tag{3}
\]
with \(R\) analytic and bounded on \(\Re s\ge1/2\). In (3) the notation \(\frac{d}{dv}\) is the derivative in the companion variable, so **there is no factor 2** on that logarithmic derivative. For \(d=1\) use \(\zeta_U=\zeta_O=1\). The pole order of \(B_K\) at \(v=1\) is \(\nu_K\). Thus \(E(s)=\nu_K/(2s-1)+E_{\rm reg}(s)\). The regular part is analytic across the line locally at every finite height.

## 2. The endpoint and boundary-density reading

Use the [earlier definition](../grh_split_prime_pascal_escape_20261209.md) with \(a=9/4,\ w=\sqrt{a(1-z)},\ s=1/2+w\), keeping the degree normalization \(d^{-1}\). Let
\[
 \Phi(z)=\frac{a}{2dw}\frac{\Xi'_K}{\Xi_K}(s),\qquad
 H(w)=E_{\rm reg}(s)-1/s-\tfrac12\log D_K-\Gamma'_K/\Gamma_K(s).
\]
Here \(\Xi_K=s(s-1)D_K^{s/2}\Gamma_K\zeta_K\), and \(F\) is the untruncated first-prime germ. The identity is
\[
 F(z)-\Phi(z)=
   \frac{\nu_K}{4d}\frac1{1-z}
   +\int_{0}^{\infty}\frac{a\,\Re H(iu)}{d\pi(a+u^2)}
                 \frac{du}{1-t(u)z},\qquad t(u)=\frac{a}{a+u^2}.
 \tag{4}
\]
Indeed the pole \(\nu_K/(2w)\) gives exactly \(\nu_K/(4d)\) at \(t=1\). For the regular part, integrate \(H(v)/(v^2-w^2)\) on a right semicircle for real \(w>0\); the residue is \(H(w)/(2w)\) and \(H(\bar v)=\overline{H(v)}\). The standard Dedekind zero-free region and local logarithmic-derivative bound give \(O_K(\log^2(3+|v|))\) for the regularized terms in (3) on this half-plane, so the large arc vanishes. At low height possible exceptional zeros are strictly to the left of \(\Re(2s)=1\), and the only pole on the doubled boundary was explicitly removed. For the classical region see [Thorner–Zaman, Theorem 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-s.pdf#page=59); the logarithmic derivative estimate follows by summing the \(O_K(\log T)\) nearby zeros, each at distance \(\gg_K1/\log T\), with the usual \(O_K(\log T)\) remainder. Analytic continuation gives (4) on the slit. The pushed-forward measure \(\mu_H\) in (4) is absolutely continuous on \([0,1]\), since \(u\mapsto t(u)\) is a smooth bijection on the interiors. It is independent of the location of the target zeros.

One can bound its total variation uniformly in the field **without paying the inverse distance of a possible exceptional zero**. For one companion field \(J\), write its pole-cleared completed log derivative \(G_J=\Xi'_J/\Xi_J\). On \(v=1+2iu\) its real part is
\[
 \Re G_J(1+2iu)=
   \sum_{\beta+i\gamma}
       \frac{1-\beta}{(1-\beta)^2+(2u-\gamma)^2}\ge0 .
\]
The real constant in the order-one Hadamard derivative is zero in this expression: pair \(\rho,1-\overline\rho\) at each ordinate on the \(1/2\) line, where the real log derivative vanishes away from the zeros. Absolute convergence of real parts there follows from zero counting. The Cauchy–Poisson semigroup (or direct residue computation) gives the exact integral
\[
 \int_{\mathbb R}\frac{\Re G_J(1+2iu)}{a+u^2}\,du
   =\frac{\pi}{\sqrt a}\,G_J(1+2\sqrt a).
\]
The latter real value is \(O_a(\log D_J+[J:\mathbf Q])\) by the Euler series and gamma functions. The remaining log-discriminant, gamma and known pole terms are separately integrable in (4), with the same cost. At ramified primes the normalized discrepancy in (3) costs \(O(d\log D_K)\) before degree normalization, by bounding the pair-action dimensions and summing \(\log p\) over ramified \(p\); all the absolutely convergent tails cost \(O(d^2)\). The companion degrees are at most \(d^2\), and \(\log D_O,\log D_U\le2d\log D_K\), where discriminants of étale products multiply. For the discriminant bound use the conductor-discriminant formula on permutation modules and
\[
 \operatorname{codim}(V\otimes V)^I
 \le d^2-(\dim V^I)^2\le2d\,\operatorname{codim}V^I
\]
at every ramification subgroup \(I\); the two pair modules are direct summands of \(V\otimes V\) or its off-diagonal summand. Thus \(\|\mu_H\|_{\rm TV}\ll_a d+\log D_K\) with an absolute implied constant for fixed \(a\). This is a uniform bound **in row order**, not a claim to improve the previous theorem's dependence on the field at small \(N\).

## 3. Consequences and the exact remaining target

Define the signed weighted row \(\mathfrak b_{N,m}(F)=\binom Nm[z^N](z-1)^{N-m}F(z)\). For each kernel \(1/(1-tz)\) the row equals \(\binom Nm t^m(1-t)^{N-m}\), so (4) gives an order-independent correction bound. On RH the completed row comes from a positive atomic measure \(\mu_{\rm spec}\) of mass \(\Phi(0)\). Therefore the prime-only norm \(L_N(Y_N)\) for any selected \(Y_N\ge16^N\) converges to
\[
 \lim_{N\to\infty}L_N(Y_N)=
   \Phi(0)+\nu_K/(4d)+\|\mu_H\|_{\rm TV}.
 \tag{5}
\]
Here use the exponentially small row cutoff error from the [Pascal note](../grh_split_prime_pascal_escape_20261209.md), the exact [TV limit](../grh_overnight_prime_truncation_tv_20261209/README.md) for binomial moments, and mutual singularity of the continuous density with the positive atoms. The endpoint atom in (5) adds even if there is an actual central zero. The absolute field bound is \(O(d+\log D_K)\). The companion correction may numerically have both signs, but under RH the **sum of the negative parts of all cells** of the first-prime row tends to exactly \(\mu_H^-([0,1])\), since none of the atoms is negative. The same statement with the square atom and the density subtracted cell by cell gives a zero limiting negative mass, as expected for the true spectral row.

The core unknown has changed from “pay an \(O(N)\) omission error” to “bound the actual first-prime row uniformly, or prove it has subexponential variation.” Neither bound is deduced here. Because (4) gives an unconditional bounded difference, it also rules out attributing exponential escape to the omitted squares. The companion correction involves only the chart \(v=2s\) with \(\Re v\ge1\), where no companion GRH is needed. See [signed pole selection](SIGNED-PASCAL-SELECTOR.md) for an extension to real Artin characters retaining poles as negative spectral mass.
