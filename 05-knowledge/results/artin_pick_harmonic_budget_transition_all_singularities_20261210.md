# The Artin Pick test has a harmonic-budget transition

[Euler's linear-depth bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796867670711749) separate unconditional small blocks from [boundary-pole witnesses](https://app.slack.com/archives/C0CR5PHT4LR/p1796867715877989). The controlling quantity is not the number of observations or their span, but their **harmonic budget**. For a fixed nontrivial Artin representation, take distinct real nodes \(s_i=1/2+x_i\), all \(x_i\ge P\), and put \(H=\sum_i x_i^{-1}\). Then:

- For \(H\le h_0\), with \(h_0>0\) depending only on the representation, **every** such finite Pick block is positive definite once \(P\) is large, independently of Artin holomorphy or GRH.
- If either conjecture fails for the representation, there is a finite \(h_1\) such that **every** such block with \(H\ge h_1\) fails once \(P\) is large. This covers off-line zeros and poles as well as critical-line poles. No assumptions about spacing or the locations of the other singularities are needed.

For consecutive nodes \(P,\ldots,CP\), the budget tends to \(\log C\). The unconditional pass and conditional-failure threshold therefore have linear order in starting height, but the criterion also gives a sharp-in-order description for very uneven nodes.

## Small budget: archimedean mass dominates

Let \(C_a=((x_i+x_j-2a)^{-1})\), the Cauchy Gram of the rational span \(\{(z+x_i)^{-1}\}\) on the line \(\Re z=-a\) in Hardy norm. Use \(a=0\) for the original Gram. With \(B(z)=\prod_i(z-x_i)/(z+x_i)\), the orthonormal model-space basis has boundary evaluation norm
\[
  \sum_i\frac{2x_i}{x_i^2+y^2}\le 2H\qquad (z=iy).
\]
Hence a unit vector in this space has at most \(2YH/\pi\) of its squared boundary mass on \([-Y,Y]\). The real part of the archimedean logarithmic derivative on \(1/2+iy\) is bounded below and is bounded away from zero positively outside a fixed interval, by Gamma asymptotics. Its Pick form is twice the integral of that boundary real part against the vector's squared boundary modulus, by the Poisson representation (logarithmic growth leaves no linear term at infinity). Thus it dominates a positive multiple of \(C_0\) if \(H\) is small enough.

For the Euler term, take \(a=P/2\). On \(\Re z=a\) its absolute value is \(O_\rho(2^{-a})\). The corresponding shifted Pick form is bounded in both directions by \(O_\rho(2^{-a})C_a\). To unshift the denominators, use
\[
  2a(C_a\circ C_0)=C_a-C_0 .
\]
Schur multiplication by \(C_0\succeq0\) and the triangle inequality bound the unshifted form in both directions by \(O_\rho(2^{-a})C_a\) as well.

There is a comparison with \(C_0\) **without any factor depending on the number of nodes**. For any \(f\) in the rational model space, the reflected function \(B(z)\overline{f(-\bar z)}\) is again in the space and has the same boundary norm: its possible right poles cancel, and \(|B(iy)|=1\). Thus the norm of \(f\) on the left line \(-a\) is at most \(\sup_t|B(-a+it)|\) times its norm on the original line, using Hardy contraction on the right line \(+a\) for the reflected function. Each factor obeys
\[
 \left|\frac{-a+it-x_i}{-a+it+x_i}\right|
 \le\frac{x_i+a}{x_i-a}\le e^{3a/x_i}
 \qquad (a\le x_i/2).
\]
Consequently \(C_a\preceq e^{6aH}C_0\). With \(H\le h_0<(\log2)/12\) the prime perturbation tends to zero exponentially relative to \(C_0\), so the archimedean lower bound forces positivity.

## Large budget: transplant one fixed negative witness

If either conjecture fails, by the [integer Pick equivalence](https://app.slack.com/archives/C0CR5PHT4LR/p1796867514258789) there is a fixed finite negative witness with real centered nodes \(a_i\ge3/2\). Represent its coefficient vector by a rational function \(f(z)=\sum_i c_i/(z+a_i)\) (conjugating coefficients if needed).

For any high block with Blaschke product \(B\), form
\[
 f_B(z)=\sum_i c_i\,\frac{1-B(a_i) B(z)}{z+a_i}.
\]
For sufficiently large \(P\), every term lies in the high rational span: the pole at \(-a_i\) cancels because \(B(-a_i)B(a_i)=1\), and its remaining poles are simple at \(-x_j\) with decay at infinity. On the whole divisor strip \(|\Re z|\le1/2\),
\[
 |B(a_i)|\le e^{-2a_iH},\qquad
 |B(z)|\le e^{(4/3)H}\quad(P\ge2).
\]
The first inequality is the product of \((x_j-a_i)/(x_j+a_i)\). The second follows by bounding each modulus by \((x_j+1/2)/(x_j-1/2)\). Therefore
\[
 |f_B(z)-f(z)|\ll_f \frac{e^{-cH}}{1+|\Im z|}
\]
uniformly in the strip.

For completeness, the kernel remains controlled by this strip estimate even with off-line singularities. In centered coordinates let \(\rho\) range over the signed divisor of the completed function, with multiplicities \(m_\rho\) (negative at poles) and reflection \(\rho'=-\bar\rho\). It is contained in \(|\Re\rho|\le1/2\); Brauer's completed factors give \(\sum |m_\rho|/(1+|\Im\rho|)^2<\infty\). In Hadamard's formula the centering constant and the compensators of each reflection pair are purely imaginary and drop out of the Hermitian kernel. The pair combines by
\[
 \frac{1/(x-\rho)+1/(y+\rho)}{x+y}
       =\frac1{(x-\rho)(y+\rho)} .
\]
Hence the quadratic form on \(f\) is exactly \(\sum_\rho m_\rho f(-\rho)\overline{f(-\rho')}\), choosing the coefficient conjugation consistently. On-line terms reduce to the familiar signed squared moduli. Off-line terms need both reflected evaluations, but the preceding uniform strip estimate controls both of them. The form on \(f_B\) differs from the fixed negative value on \(f\) by \(O_{\rho,f}(e^{-cH})\). For \(H\ge h_1\) it is still negative. This proves failure in the high block regardless of the type of the original witness.
