# A 3.94× algebraic prime-window criterion for quadratic conductor-five GRH

**Proved equivalence.** Let \(\chi_5\) be the primitive quadratic character modulo \(5\), with values \(1,-1,-1,1,0\) on \(1,2,3,4,0\). There is one fixed nonnegative algebraic kernel \(K\) supported on \([1/R,1]\), \(R<3.94\), such that
\[
 \operatorname{GRH}(L(s,\chi_5))\quad\Longleftrightarrow\quad
 \sum_p\chi_5(p)p^{-2}K(N/p)\le0
 \quad\text{for all integers }N\ge e^{100}.
\]
On GRH the bound also holds for real \(X\ge e^{100}\) with strict negative margin \(M(3/2)X^{-3/2}/(500\log X)\), where \(M\) is the Mellin transform of \(K\). No RH for \(\zeta\) is assumed.

## 1. Window and the obstruction to false positives

Use the [hyperbolic beta profile](grh_chi4_hyperbolic_window_20261210.md#1-fixed-kernel-and-its-exact-zero-line) with the altered parameters
\[
 \sigma=\tfrac32,\quad \eta=10^{-4},\quad
 w=480000\log(1000001/1000000),\quad
 v=205000\log(1000001/1000000),\quad c=w+v .
\]
For \(P(t)=[\cosh(\eta w)-\cosh(\eta t)]_+^2\), put
\[
 K(e^{-t})=e^{\sigma t}\bigl(P(t-w)+P(t-w-2v)\bigr).
\]
This is \(C^1\) and piecewise smooth; the same partial-power evaluation makes its values at rational arguments algebraic. Its support ratio is \(e^{2c}<3.94\). The hyperbolic Dirichlet energy argument and the two equal shifts put every zero of \(M(s)\) on \(\Re s=\sigma\).

There are no positive real zeros to obstruct the positive-kernel converse. For \(a>0\), writing \(f(t)=t^{-a}\),
\[
 L(a,\chi_5)=\sum_{k\ge0}
 [f(5k+1)-f(5k+2)-f(5k+3)+f(5k+4)]>0.
\]
Every block is strictly positive by strict convexity, since the first adjacent decrement exceeds the second. Block grouping agrees with the Dirichlet series at \(a>0\) by bounded partial sums of the coefficients. In particular there is no central zero. The [integer-sign Landau argument](grh_chi4_table_free_resolvent_window_20261210.md#4-converse-and-archive-route) now applies with this positivity in place of beta positivity. The derivative is \(O(X^{-2})\), and the logarithmic singularity at \(2-\rho\) of any right-half nontrivial zero survives, since \(\Re(2-\rho)<\sigma\). No real singularity can occur at or before it. This proves the converse for this fixed kernel.

## 2. The conductor-five spectral certificate

Let \(M_0=M(\sigma)\), and center the normalized log density \(g\) on \([-c,c]\). Use
\[
  F_\gamma(u)=\int_{-c}^c e^{(-u+i\gamma)t}g(t)\,dt,\qquad
  M(\sigma+u-i\gamma)=M_0e^{-(u-i\gamma)c}F_\gamma(u).
\]
The [exact rational interval replay](../../04-computation/experiments/grh_chi5_hyperbolic_window_20261210.js) uses the first 24 positive [LMFDB ordinates](https://www.lmfdb.org/L/1/5/5.4/r0/0/0), all below \(T=55\), and verifies the following bounds counting both signs:
\[
\begin{array}{ll}
 \text{head at }u=0 & <0.443,\\
 \text{tail at }u=0 & <0.0385,\\
 \text{head first derivative budget plus tail Lipschitz budget on }[0,1]& <1.07.
\end{array}
\]
For the head, use \(B(w\gamma)\cos(v\gamma)\) with \(B(x)=15((3-x^2)\sin x-3x\cos x)/x^5\), plus the [hyperbolic profile errors](grh_chi4_hyperbolic_window_20261210.md#2-a-transparent-profile-error-bound). These apply since \(\delta=\eta w<1/20000\) as before. For the tail, [Bennett–Martin–O'Bryant–Rechnitzer, Cor. 1.2](https://arxiv.org/abs/2005.02989) implies that the count of ordinates of both signs is at most
\(\frac{t}{\pi}\log\frac{5t}{2\pi e}+2\log t\) for \(t\ge55\): their additive error \(0.298\log(5t)+4.358\) is smaller than \(2\log t\) in this range. Integrating \(3N(t)/t^4\) and subtracting \(48/T^3\) bounds \(\sum_{|\gamma|>T}|\gamma|^{-3}\). The same beta argument bounds the centered tail derivative by \(2400\) times this sum; the replay checks the third-derivative variation bound for the changed \(w,c\). The head's Taylor remainder costs at most \(48 c^2e^c u^2/2<24u^2\).

Symmetry gives \(F_0(u)\ge1\). Consequently on conductor-five GRH,
\[
 \sum_\rho |M(\sigma+u-i\gamma)|-\tfrac12 M(\sigma+u)
 \le M_0 e^{-cu}(-0.018+1.07u+24u^2),\qquad 0\le u\le1 .
\]

## 3. From shifted budget to the cutoff

Use the [compact explicit-formula argument for the beta window](grh_chi4_hyperbolic_window_20261210.md#4-effective-sign-and-converse), replacing the character by \(\chi_5\). All its trivial-zero contributions, including the even character's trivial zero at \(s=0\), are nonpositive. The square term uses \(\chi_5^2\), so the single omitted prime is now \(5\), outside the range once \(X\ge e^{100}\).

For clarity, the error constants carry over at the smaller cutoff as follows. The bounds \(R<5,\ \|K\|_\infty/M_0<20,\ \|y K'(y)\|_\infty/M_0<220\) follow from \(w>0.479,\ c<0.685\) and the profile sup bounds \(1,4\) for \(p_\eta,p_\eta'\). The square term uses [Axler's bound](https://math.colgate.edu/~integers/s52/s52.pdf), already valid at \(t=e^{35}\) and hence throughout \(t\ge\sqrt X\), yielding error \(260M_0 X^{-\sigma-u}/(\log X)^3\). For higher powers, the [weighted bound for the earlier window](grh_chi4_narrow_shifted_window_20261210.md) uses \(2(\log X+2)\le (RX)^{1/12}\), also true for \(\log X\ge100\); its error bound \(324M_0 X^{-\sigma-u-1/6}\) is unchanged. The integrated \(u\ge1\) remainder is at most \(140M_0X^{-2}\) by the same sup and support bounds. Writing \(\ell=\log X\), integrating the shifted inequality gives
\[
 \frac{\ell X^\sigma H_K(X)}{M_0}
 \le -0.018(1-c/\ell)(1-e^{-\ell})
      +\frac{1.07}{\ell}+\frac{48}{\ell^2}+\frac{260}{\ell^3}
      +324e^{-\ell/6}+140\ell e^{-\ell/2}.
\]
The negative factor's magnitude increases and every positive term decreases for \(\ell\ge100\). The interval replay gives a strict margin \(>1/500\) at 100. The effective sign uses the first 24 zeros only for bounding the head, not as a substitute for GRH on the full spectrum.
