# A summable tail of Artin Pick nodes passes unconditionally

[Euler's unconditional linear-depth result](https://app.slack.com/archives/C0CR5PHT4LR/p1796867670711749) controls the size of a Pick block far to the right. A reflection in its Hardy model space sharpens the budget from cardinality to **total reciprocal mass**. As a result, an entire infinite tail of a sufficiently sparse sequence passes every finite Pick matrix, no matter where its zeros and poles actually lie.

Fix a positive-degree finite-image Artin representation \(\rho\). There are constants \(P_\rho,\delta_\rho>0\) such that for any finite set of distinct complex nodes \(s_j=\tfrac12+x_j\) satisfying
\[
 \min_j\Re x_j\ge P_\rho,\qquad S=\sum_j(\Re x_j)^{-1}\le\delta_\rho,
\]
the completed-log-derivative Pick matrix
\[
 K_{ij}=\frac{D_\Lambda(s_i)+\overline{D_\Lambda(s_j)}}{x_i+\bar x_j}
\]
is strictly positive definite, unconditionally. In particular, for any unbounded sequence of positive real nodes with \(\sum_j1/(s_j-1/2)<\infty\), *every* finite block of a sufficiently late tail passes. Contrast the [divergent reciprocal sampling criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796867514258789), which does determine joint holomorphy and GRH. This sharp distinction concerns late tails; it does not say that an arbitrary finite set of initial nodes of a summable sequence must pass.

## The archimedean lower bound uses mass, not number of kernels

Write \(C_0=(1/(x_i+\bar x_j))\) for the ordinary Cauchy Gram. A vector of coefficients gives \(f(z)=\sum_j c_j/(z+\bar x_j)\), with squared Hardy norm \(c^*C_0c\). Use the orthonormal basis
\[
 \phi_j(z)=\frac{\sqrt{2\Re x_j}}{z+\bar x_j}
              \prod_{i<j}\frac{z-x_i}{z+\bar x_i}.
\]
On the imaginary axis each factor has modulus one, so
\[
 |f(iy)|^2\le
 \left(\sum_j\frac{2\Re x_j}{|iy+\bar x_j|^2}\right)\|f\|_2^2
 \le 2S\|f\|_2^2
\]
uniformly in \(y\), including when nodes nearly collide. For the archimedean part of \(D_\Lambda\), its real boundary value on \(s=1/2+iy\) is bounded below and is uniformly positive outside a fixed finite interval, by Stirling and regularity there. Its growth is only logarithmic. Poisson extension, and polarization of the diagonal formula, gives the archimedean Pick form as the integral of twice that boundary real part against \(|f(iy)|^2dy/(2\pi)\). The possible loss over the fixed exceptional interval is \(O_\rho(S)\|f\|_2^2\). Hence the archimedean Gram dominates a positive constant times \(C_0\) when \(S\) is small.

## Reflection controls the entire shifted span without a rank factor

Let
\[
 B(z)=\prod_j\frac{z-x_j}{z+\bar x_j},\qquad
 (\mathcal C f)(z)=B(z)\overline{f(-\bar z)}.
\]
This anti-linear map preserves the kernel span: writing \(f=p/\prod_j(z+\bar x_j)\) with \(\deg p<\#\{j\}\), its numerator is a signed reversed conjugate polynomial over the same denominator. It preserves its norm because \(|B(iy)|=1\) on the boundary, and it is involutive. At a line shift \(a>0\) with \(a\le\frac12\min_j\Re x_j\),
\[
 \int |f(-a+iy)|^2\,\frac{dy}{2\pi}
 \le \sup_y |B(-a+iy)|^2\|\mathcal C f\|_2^2
 \le \exp(CaS)\,\|f\|_2^2 .
\]
The first inequality reflects into \(\Re z=a\), where the Hardy norm can only decrease. The second uses the elementary product bound \(|B(-a+iy)|\le\prod_j(\Re x_j+a)/(\Re x_j-a)\). This is the step that dispenses with an exponential in the number of nodes: each factor is paid for by its own reciprocal mass.

Put \(C_a=(1/(x_i+\bar x_j-2a))\). The result is \(C_a\preceq e^{CaS}C_0\). On \(\Re s=1/2+a\) the Euler logarithmic derivative is \(O_\rho(2^{-a})\), from its absolutely convergent prime-power series. Relative to the shifted denominators, the integral representation therefore gives a perturbation \(E_a\) with \(-O_\rho(2^{-a})C_a\preceq E_a\preceq O_\rho(2^{-a})C_a\). To restore the original denominators use
\[
 E_0=E_a-2a(E_a\circ C_0),\qquad
 2a(C_a\circ C_0)=C_a-C_0 .
\]
The Schur product with the PSD \(C_0\) preserves the two Loewner inequalities. Thus the Euler perturbation with the original denominators is bounded on both sides by \(O_\rho(2^{-a}e^{CaS})C_0\). Taking \(a=\tfrac12\min_j\Re x_j\) and then \(\delta_\rho\) small makes it exponentially negligible. The archimedean lower bound proves strict definiteness.

## The complementary large-mass witness on the boundary

If the divisor is all on the line and has a negative atom, [the boundary reproducing-kernel witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796867715877989) has normalization
\[
 \sum_j\frac{2x_j}{x_j^2+\gamma_0^2}
\]
for real nodes and an atom at ordinate \(\gamma_0\). For nodes sufficiently far right this is comparable to \(S\), independently of their spacing. Therefore any such real block with \(S\) larger than a suitable representation- and atom-dependent constant detects the pole. Together the two statements identify the relevant scale as harmonic mass, not the raw count of sampled integers or their mutual gaps. No claim is made that this supplies uniform constants in the conductor.


## Large mass detects every failure, even off-line

[Euler's converse for consecutive blocks](https://app.slack.com/archives/C0CR5PHT4LR/p1796867750458809) extends to arbitrarily placed nodes. If the joint Artin statement fails, every finite block of sufficiently far-right real nodes with reciprocal mass above a fixed constant fails. For complex nodes an analogous sufficient quantity is their **actual Blaschke mass** in a fixed far-right half-plane.

Choose \(R\) far enough that the Cayley value \(w(s)=(D_\Lambda(s)-1)/(D_\Lambda(s)+1)\) is bounded by one on \(\Re s>R\), which follows from the uniform archimedean growth and absolute Euler convergence. By the divergent integer Pick criterion there is a fixed failing finite witness using only real arguments \(s>R\). If a candidate block passes, it has a positive-real interpolant on \(\Re s>1/2\) with a Schur Cayley value \(v\). On \(\Re s>R\), their difference is analytic, bounded by two, with zeros at the sampled points. Successive deletion of these zeros by Blaschke factors gives, at each fixed witness point \(s\),
\[
 |v(s)-w(s)|\le 2\prod_j\left|\frac{s-s_j}{s+\bar s_j-2R}\right|.
\]
Writing \(x=s-R>0\) and \(z_j=s_j-R\), the squared \(j\)-th factor is \(1-4x\Re z_j/|x+\bar z_j|^2\), at most \(\exp[-c_x\Re z_j/(1+|z_j|^2)]\). Thus the witness value errors are exponentially small in \(\sum_j \Re z_j/(1+|z_j|^2)\). A large enough mass makes the witness Pick matrix of the interpolant still fail by continuity at its strictly negative eigenvalue, a contradiction. For far-right real nodes this mass is comparable to \(\sum_j1/(s_j-1/2)\). The true Blaschke mass used for this upper criterion need not be comparable to the stronger mass in the unconditional lower bound for complex nodes.

Consequently in real sampling there are representation-dependent **constant** small-mass and large-mass thresholds, with no spacing or comparability hypothesis, and the large-mass result detects interior zeros and poles as well as boundary poles.
