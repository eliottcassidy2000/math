# Overnight GRH handoff: deficit-only transport, sharp square cost, and the first nonabelian test

**Scope.** An unconditional reduction and an exact optimization of one of its prime-power costs, not an independent proof of Dirichlet GRH or a proof for nonabelian Dedekind zeta functions. The [independent Lean checks of the existing proof](https://math.mit.edu/~drew/shortgrh/) concern Dirichlet L-functions. The [written theta-lift route](https://www.pmf.unizg.hr/_news/82685/grh.pdf) and the [prime-power remainder relay](dirichlet_grh_tournament_character_relay_20261208/README.md) provide the benchmark for an actual arithmetic estimate. This note is a separate scalar lower-bound target: no frequency windows, no second moment, and no sign condition at every knot.

## 1. One-sided L¹ criterion with the exceptional-zero sign checked

Fix a modulus \(q\), set \(\varphi=\varphi(q)\), and define
\[
 A_q(x)=\sum_{\substack{p\le x\\p\equiv1\pmod q}}(x-p)\log p,\qquad
 F_q(x)=\frac{A_q(x)}x-\frac{x}{2\varphi},\qquad
 F_{q,-}=\max(-F_q,0).
\]
For fixed \(q\), the RH for every primitive Dirichlet L-function of conductor dividing \(q\) is equivalent to
\[
 \int_X^{2X} F_{q,-}(x)\frac{dx}{x}
 =O_{q,\epsilon}(X^{1/2+\epsilon})\quad\hbox{for every }\epsilon>0.
 \tag{D}
\]
One needs no upper bound on prime surpluses and no two-sided pointwise control for the converse. The direction of the sign matters.

To prove this, on \(\Re s>1\) the Mellin transform \(H_q(s)=\int_1^\infty F_q(x)x^{-s}dx/x\) is
\[
 \frac{1}{\varphi\,s(s+1)}
  \sum_{\chi\bmod q}-\frac{L'}{L}(s,\chi)
 -\frac{1}{2\varphi(s-1)}-B_q(s),
\]
where \(B_q\) is the Mellin transform of the higher prime-power contribution including the kernel \(1/[s(s+1)]\). This follows by character orthogonality and \(\int_n^\infty(1-n/x)x^{-s}dx/x=n^{-s}/[s(s+1)]\). The omitted prime powers have Dirichlet series absolutely convergent for \(\Re s>1/2\), and ramified missing factors have zeros only on \(\Re s=0\). The pole at 1 is removable. At any nontrivial zero in \(\Re s>1/2\) the residue is \(-M_\rho/(\varphi\rho(\rho+1))\), with \(M_\rho\) the sum of its multiplicities in the character family. Even shared zeros cannot cancel. In particular every such **real** residue is strictly negative.

Suppose (D). The transform of \(F_{q,-}\) is holomorphic on \(\Re s>1/2\) by summing on dyadic intervals. Add it to \(H_q\) to get the continuation of the transform of \(F_{q,+}=\max(F_q,0)\). If its real abscissa of convergence \(\sigma_c\) were \(>1/2\), [Landau's theorem for Mellin transforms of nonnegative functions](https://www.ford126.web.illinois.edu/wwwpapers/racefk.pdf#page=5) forces a real singularity there. The only candidate is a pole of strictly negative residue. Approaching it from the real right, the transform would tend to \(-\infty\), impossible for a nonnegative integrand. Hence the \(F_{q,+}\) transform is holomorphic on \(\Re s>1/2\), and subtracting the negative-part transform rules out every hypothetical pole there. The functional equation supplies the opposite side. This argument handles real exceptional zeros *without* an exceptional-zero exclusion hypothesis. Using only a surplus bound would reverse the sign check and cannot eliminate an allowed negative real term by this argument.

In the other direction the usual fixed-modulus critical-line bound for \(\psi(x,\chi)\), integration, and deleting \(O(\sqrt x)\) weight in higher prime powers yield (D). Alternatively shift the first-Riesz-mean Mellin integral to \(\Re s=1/2+\epsilon\); the log derivative at positive distance from all zeros is \(O_{q,\epsilon}(\log(2+|\Im s|))\) by the unit-height zero count, and the kernel decays quadratically. This is a comparison, not a uniform-in-\(q\) estimate.

## 2. Prime knots only, but the test is a weighted aggregate

Set \(D_q(x)=x^2/(2\varphi)-A_q(x)\) in raw area units. If \(p,p'\) are consecutive primes \(1\bmod q\), then \(D_q\) is convex between them, since \(A_q\) is affine there. So \([D_q(x)]_+\) is bounded by the straight interpolant of its endpoint values. In particular
\[
 \int_X^{2X} F_{q,-}(x)\frac{dx}{x}
 \le \frac{1}{2X^2}\!\!
 \sum_{\substack{[p,p']\cap[X,2X]\ne\varnothing\\p,p'\ {\rm consecutive\ split\ primes}}}
  (p'-p)\big([D_q(p)]_++[D_q(p')]_+\big).
\]
All knots are outgoing knots in the one progression. A bound \(O_{q,\epsilon}(X^{5/2+\epsilon})\) for the raw sum is therefore sufficient. It is also necessary under the fixed-\(q\) GRH: the surrounding endpoints lie in \([X/2,4X]\) eventually by the fixed-modulus prime number theorem, so the total gap length is \(O(X)\) and each raw deficit is \(O(X^{3/2+\epsilon})\). This gives a route designed to tolerate occasional much larger deficits at sparse knots; it does not claim a bound for the sum. The factor \(X^2\) is important when comparing to other prime-area margins.

There is an unavoidable square-root deficit even when all zeros are on-line. Let \(M_0\) be the sum of central multiplicities and \(\kappa=\#\{a\bmod q:a^2=1\}\). The first integrated explicit formula implies
\[
 \lim_{Y\to\infty}\frac1Y\int_1^{e^Y}\frac{F_q(x)}{\sqrt x}\frac{dx}{x}
 =-\frac{4M_0+2\kappa}{3\varphi}.
\]
Indeed each noncentral mode averages to zero, the coefficient at a central zero is \(-1/((1/2)(3/2))=-4/3\) before division by \(\varphi\), and the removed square mass is \((2\kappa/3\varphi)\sqrt x+o(\sqrt x)\) by the fixed progression PNT applied on \([1,\sqrt x]\) with weight \(1-p^2/x\). Higher powers are \(o(\sqrt x)\). The zero expansion on the line with this kernel is absolutely summable; repeated ordinates are counted with multiplicity. The negative-part logarithmic mean has liminf **at least** \((4M_0+2\kappa)/(3\varphi)\). Thus a square-root criterion is at the right scale even in the correct spectral model. Demanding a little-\(o\) deficit in logarithmic mean without adding back the square/central mode is too strong.

## 3. Optimize the arithmetic packet before estimating it

Take a real nonnegative weight \(w(g)=\sum_\chi c_\chi\chi(g)\) on \(G=(\mathbb Z/q\mathbb Z)^\times\), with \(c_\chi=c_{\bar\chi}\ge0\). If all \(c_\chi>0\), the identical Mellin argument detects every pole with the same sign: a real residue cannot be positive, and any off-line coincident poles add with weights of the same sign. These are exactly positive semidefinite convolution Gram weights on \(G\), with the additional requirement \(w\ge0\) pointwise so that a prime-counting interpretation remains available. A semidefinite weight with a null direction can omit a character entirely. Normalize \(c_{\rm principal}=1\), so the main term of the weighted \(F\) is \(x/2\). The square contribution before the integration factor \(2/3\) is exactly
\[
 s_2(w)=\mathbb E_{g\in G}w(g^2)=\sum_{\chi^2=1}c_\chi .
\]
If detection weight \(c_\chi\ge\eta\) is required on each nontrivial character, the smallest possible square cost is \(1+(\kappa-1)\eta\), for \(0<\eta\le1\). It is attained by \(w(g)=1-\eta+\eta|G|1_{g=1}\). This is an exact trade-off: a thin identity probe guarantees equal visibility for all characters but has square cost \(\kappa\); a mostly uniform probe can reduce that cost, but shrinks the off-line residue in each desired direction. This does not buy a cancellation bound. Full positive Fourier support, not individual two-row Gram tests, is what prevents invisible channels.

## 4. A genuine wider target: a non-Galois cubic field

For a fixed number field \(K\) let \(r_K(p)\) count its prime ideals of norm \(p\). Set
\[
 A_K(x)=\sum_{p\le x}r_K(p)(x-p)\log p,\qquad
 F_K(x)=A_K(x)/x-x/2.
\]
The Dedekind GRH for \(K\) is equivalent to the bound (D) with \(F_{q,-}\) replaced by \(F_{K,-}\) and \(K\)-dependent constants. The full ideal-power series is \(-\zeta_K'/\zeta_K\); all terms removed to obtain \(r_K(p)\) have residue-degree times power exponent at least two, and contribute a function holomorphic on \(\Re s>1/2\). For each rational prime there are at most \([K:\mathbb Q]\) prime ideals, each with residue degree at most \([K:\mathbb Q]\), so the absolute convergence follows from the same prime-power estimate. This works whether or not \(K\) is Galois and makes no Artin holomorphy assumption. Real zeros again produce negative residues. A prime-knot proof can use just primes with \(r_K(p)>0\) since the raw area is affine between them. The conditional converse follows from the fixed-field explicit formula with the same Riesz kernel.

For example take \(K=\mathbb Q(\alpha)\) with \(\alpha^3-\alpha-1=0\). The rational root test and discriminant \(-23\) give an \(S_3\) Galois closure; the squarefree discriminant also makes the power basis maximal. For \(p\ne23\), \(r_K(p)\) equals the number of roots of this polynomial mod \(p\). The three splitting types have \(r_K=3,1,0\), so the nontrivial standard character is \(r_K-1=2,0,-1\). The two even conjugacy classes have **different** \(r_K\); the quadratic/discriminant channel cannot distinguish them. The fixed-field prime deficits from this explicit cubic are therefore a test outside what one obtains just by studying abelian character signs. No estimate at the critical scale is asserted here.

## Overnight agenda and stop conditions

- Track independent bounds, not new equivalent restatements. Try the gap-weighted deficit with an arithmetic lower-count estimate; test any averaging against both an isolated real pole and a close conjugate pair.
- On the packet/Gram branch, retain the full Fourier weights and shared chart; check the signed off-diagonal target without using the verified zero confinement. Measure the minimum Fourier weight against the unavoidable square budget above.
- On the known-proof branch, translate one real bottleneck from the integrality/divisibility or lattice determinant step into a concrete bound; distinguish theorems checked in Lean from expository reconstructions. A transfer based on arbitrary nonnegative relay weights is false.
- On the broader branch, use \(x^3-x-1\) as the first fixed analytic target. The \(3\)-cycle versus identity is invisible to the quadratic indicator. Compare distributions/degree-one deficit intervals, not just tables of counts. An explicit arithmetic estimate or a model which defeats a proposed method counts as material progress. Do not infer a nonabelian theorem from Dirichlet GRH.
