# Exact one-sided odd/odd obstruction for alternating continued fractions

This sharpens [Shannon's transcendental-control obstruction](https://github.com/eliottcassidy2000/math/commit/48f3a84f5e9662398db6282b5f5d4caa7e65916f) for the [one-sided threshold suggested by the GRH-filter edge](https://app.slack.com/archives/C0CR5PHT4LR/p1796917448100199). It does not determine the continued fraction of the actual phase boundary.

Let
\[
 \xi=[0;E_1,1,E_2,1,\ldots],\qquad E_i\text{ even},\quad E_i\ge E_0\ge6,
\]
where \(E_0\) is even. Define \(\lambda_+(\xi)\) as the liminf of \(q^2(p/q-\xi)\) over reduced odd/odd fractions \(p/q>\xi\). There is an exact two-value formula per favorable block, not just a uniform lower bound.

At the block beginning with \(E_i\), use the even convergent of index \(n=2i-2\). Put
\[
E=E_i,\quad
\rho=q_{n-1}/q_n,\quad
\theta=[0;1,E_{i+1},1,E_{i+2},\ldots],\quad
\alpha=E+\theta.
\]
Then
\[
\lambda_+(\xi)=
 \liminf_{\substack{i\to\infty\\i\ {\rm odd}}}
 \min\left\{
       \frac{(1+\rho)(E+\theta-1)}{E+\theta+\rho},
       \frac{(E-1+\rho)(1+\theta)}{E+\theta+\rho}
     \right\}.
\]
In particular
\[
 \frac{2E_0-1}{\sqrt{E_0(E_0+4)}}\ \le\lambda_+(\xi)\le2.
\]
Both endpoints are sharp. The left one is attained by constant \(E_0\), and more generally precisely when there are arbitrarily long runs of \(E_0\) arbitrarily far out in the sequence. The right one is attained precisely when \(E_i\to\infty\). Thus at \(E_0=6\) the optimal uniform obstruction is \(11/\sqrt{60}\), and rapidly growing digits give the exact value 2 without needing periodicity or a signed norm.

## Exclude all other good rational approximants directly

Write convergent vectors \(C_j=(p_j,q_j)\). Every sufficiently large denominator \(q\) lies in one unique interval \(q_{n-1}\le q<q_{n+1}\) with \(n\) even. In the unimodular basis \(C_n,C_{n-1}\), write \((p,q)=a C_n+b C_{n-1}\) and \(u=q/q_n=a+b\rho\). The exact upper approximation coefficient is
\[
   q^2(p/q-\xi)=u\left(b-\frac{u}{\alpha+\rho}\right),
   \qquad \rho\le u<E+\rho<\alpha+\rho.
\]
This uses the positive determinant of the upper neighbor \(C_{n-1}\) over the lower \(C_n\), and is obtained directly by cross-multiplication with \(\xi=(\alpha p_n+p_{n-1})/(\alpha q_n+q_{n-1})\). Upper approximants require \(b\ge1\).

Modulo two, each upper convergent \(C_{n-1}\) is \((1,0)\), and the lower convergents \(C_n\) alternate \((0,1),(1,1)\), with \((0,1)\) when \(i\) is odd. These follow by multiplication of the successive even digit and unit digit matrices. In particular \(q\) odd forces \(a\) odd. For \(b=2\), \(u\ge\rho\) gives \(a\ge-\rho>-1\), so \(a\ge1\) and \(u\ge1+2\rho>2\) once \(\rho\ge6/7\); the coefficient exceeds \(u\). For \(b\ge3\), compare with \(u(3-u/(\alpha+\rho))\), a concave function whose values at \(u=\rho,E+\rho\) are both greater than 2 using \(E\ge6,\rho\ge6/7\). The latter bound on \(\rho\) holds from the first completed block onward.

Thus only \(b=1\) can contribute below 2. Then \(0\le a<E\), and parity permits exactly odd \(a\) in the favorable blocks \(i\) odd. Such fractions are already reduced by unimodularity. Their coefficient \((a+\rho)(\alpha-a)/(\alpha+\rho)\) is concave in \(a\), so its minimum is at \(a=1\) or \(E-1\). Both endpoint values are less than 2. This proves the formula without needing a classification of general semiconvergents near the threshold.

## Endpoint rigidity

Both backward and forward tails evolve via the increasing maps
\[
T_E(z)=\frac{E+z}{E+z+1}.
\]
For constant \(E_0\) the fixed point \(\eta\in(0,1)\) satisfies \(\eta^2+E_0\eta=E_0\). In any sequence with digits at least \(E_0\), the forward tail is at least \(\eta\) by comparison with iterating \(T_{E_0}\) from zero, and the backward tail satisfies \(\liminf\rho\ge\eta\) by the same iteration bound. Each displayed endpoint function is strictly increasing in \(E,\theta,\rho\) where the others are fixed. They coincide at \(E_0,\eta,\eta\), with value \((2E_0-1)/(E_0+2\eta)=(2E_0-1)/\sqrt{E_0(E_0+4)}\). Equality in the liminf forces the central digit to be \(E_0\) and both tails to approach \(\eta\) along a favorable subsequence. Strict monotonicity of \(T_E\), a uniform gap when its first larger digit is in any fixed position, and contraction through repeated \(E_0\) show this is equivalent to arbitrarily long constant runs. The favorable parity is automatic for the centers of sufficiently long runs.

For the upper endpoint, if all digits tend to infinity, both tails tend to 1 and the two endpoint formulas tend to 2. Conversely a bounded digit subsequence either gives bounded central \(E\) in infinitely many favorable blocks, or gives a bounded neighboring digit in such blocks. In the first case the first endpoint stays uniformly below 2; in the second one of the bounds \(1+\rho\) and \(1+\theta\) stays uniformly below 2. This proves the asserted endpoint characterization.

These are exact comparison controls for the parity-sensitive approximation problem; none implies which case the analytic GRH-filter boundary realizes.
