# A 4.015× algebraic Dirichlet beta GRH window from a hyperbolic profile

**Proved equivalence.** A single fixed nonnegative algebraic kernel \(K\) with support ratio \(R<4.015\) gives
\[
  \operatorname{GRH}(L(s,\chi_{-4}))
     \quad\Longleftrightarrow\quad
  \sum_p\chi_{-4}(p)p^{-2}K(N/p)\le0
       \quad\text{for all integers }N\ge e^{190}.
\]
The forward sign is strict for real \(X\ge e^{190}\), with margin \(M(3/2)X^{-3/2}/(1000\log X)\), where \(M\) is the Mellin transform of \(K\). This narrows the [previous algebraic ratio 4.34](grh_chi4_narrow_shifted_window_20261210.md) at the cost of a higher explicit cutoff. Only beta GRH is assumed for the forward implication. The [2.55 obstruction](grh_chi4_slab_psd_width_20261210.md) remains a separate lower bound.

## 1. Fixed kernel and its exact zero line

Set
\[
 \sigma=\tfrac32,\quad \eta=10^{-4},\quad
 w=434000\log(1000001/1000000),\quad v=261000\log(1000001/1000000),
 \quad c=w+v .
\]
Define \(P(t)=[\cosh(\eta w)-\cosh(\eta t)]_+^2\) and
\[
                     K(e^{-t})=e^{\sigma t}\bigl(P(t-w)+P(t-w-2v)\bigr).
\]
Here \([b]_+=\max(b,0)\). The kernel is \(C^1\) and piecewise smooth, with log support \([0,2c]\) and \(R=e^{2c}<4.015\). At every positive rational argument its value is real algebraic: the two shifts exponentiate to rational numbers, and the hyperbolic cosines and exponential multiplier are rational powers of positive rationals and their reciprocals. Normalization is needed only in the proof, not in the arithmetic evaluation.

After removing the center translation, its Mellin multiplier is the hyperbolic profile transform times \(\cosh(v(s-\sigma))\). The latter has zeros only on \(\Re s=\sigma\). For the profile let
\[
 J_d(r,z)=\int_0^r(\cosh r-\cosh t)^d\cos(zt)\,dt,\qquad d=0,1,\ldots .
\]
A direct induction from \(J'_d=d\sinh r\,J_{d-1}\) and \(J_0=\sin(zr)/z\) gives
\[
 J_d''-2d\coth r\,J_d'+(z^2+d^2)J_d=0 .
\]
Indeed the derivative of the left side is \(d\sinh r\) times the left side at \(d-1\), and the constant at \(r=0\) is zero for \(d\ge1\). Put \(Y=J_d/(\sinh r)^d\). It solves
\[
             -Y''+d(d+1)\operatorname{csch}^2 r\,Y=z^2Y .
\]
At the origin the nonzero regular solution is \(Y(r)\sim C_d r^{d+1}\). If \(J_d(r_0,z)=0\) at a fixed positive \(r_0\), integrate against \(\bar Y\) on \([0,r_0]\); both boundary terms vanish and the energy is strictly positive, so \(z^2>0\) is real. For our profile \(d=2,\ r_0=\eta w,\ z=i(s-\sigma)/\eta\). Thus every profile zero also lies on the line \(\Re s=\sigma\). This replaces the box-factor zero argument by a positive Dirichlet energy and ensures that no singularity in the detection strip \(1<\Re s<3/2\) can be erased.

## 2. A transparent profile error bound

Write \(\delta=\eta w<1/20000\), and use the scaled coordinate \(r=t/w\in[-1,1]\). Up to normalization the scaled profile is \((1-r^2)^2 E(r)^2\), with
\[
 E(r)=\frac{\sum_{k\ge1}\delta^{2k}(1+r^2+\cdots+r^{2k-2})/(2k)!}
            {\sum_{k\ge1}\delta^{2k}/(2k)!}.
\]
For derivatives through order 3, every \(\|(E-1)^{(j)}\|_\infty\le6\delta^2\). Indeed the \(k=1\) term cancels, the denominator is at least \(\delta^2/2\), and the rest is bounded by \(\sum_{k\ge2}2\delta^{2k-2}(k-1)(2k)^j/(2k)!\); at \(j=3\) its first coefficient is \(16/3\) and successive ratios are at most \(\delta^2\). Hence the same derivative bounds for \(E^2-1\) are \(20\delta^2\).

Let \(p_\eta\) denote the normalized density in \(r\), and \(p_0=15(1-r^2)^2/16\) on \([-1,1]\). Normalization gives \(\|p_\eta-p_0\|_1\le40\delta^2\). The product rule and the polynomial derivative bounds \(1,4,8,24\) also give \(\|(p_\eta-p_0)^{(j)}\|_\infty\le2000\delta^2\) for \(j\le3\) on the interval. Both densities and their first derivatives vanish at its endpoints. The distributional third derivative of their difference, extended by zero, thus has total variation at most \(8000\delta^2\), counting the two endpoint masses. The Fourier error is bounded by \(40\delta^2\) everywhere and by \(8000\delta^2/|x|^3\) for nonzero frequency \(x\).

The reference Fourier transform is elementary:
\[
                  B(x)=15\,\frac{(3-x^2)\sin x-3x\cos x}{x^5}.
\]
For the centered log distribution after the two shifts, the reference transform is \(B(w\gamma)\cos(v\gamma)\). Its derivative in \(\gamma\) has error at most \(40c\delta^2\). Above \(T=58\), the coefficient bound
\[
 |B(w\gamma)|\le \frac{15}{(w|\gamma|)^3}
                    \sqrt{1+\frac{3}{(wT)^2}+\frac{9}{(wT)^4}}
\]
follows by taking the Euclidean norm of the sine and cosine amplitudes. This is sharper than summing those amplitudes separately.

## 3. Certified shifted budget

Put \(M_0=M(\sigma)\), and let \(g\) be the centered normalized log density supported in \([-c,c]\), including both shifts. Thus
\[
 F_\gamma(u)=\int_{-c}^c e^{(-u+i\gamma)t}g(t)\,dt,\qquad
 \frac{M(\sigma+u-i\gamma)}{M_0}=e^{-(u-i\gamma)c}F_\gamma(u).
\]
The [outward interval replay](../../04-computation/experiments/grh_chi4_hyperbolic_window_20261210.js) encloses the head over the first 24 positive [Platt–LMFDB ordinates](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0), with both signs counted, by \(0.4422\) at \(u=0\). Using the [Bennett–Martin–O'Bryant–Rechnitzer count](https://arxiv.org/abs/2005.02989) and subtracting \(N(T)/T^3=48/T^3\) in partial summation, the tail is bounded by \(0.0485\). These bounds include the hyperbolic-profile error from section 2.

For \(0\le u\le1\), Taylor-expand the head in \(u\). Its total linear cost is bounded by the sum of the moduli of the centered reference derivatives in section 2 plus their errors. Its quadratic cost is at most \(48(c^2e^c/2)u^2<24u^2\). The tail linear cost is bounded by differentiating and integrating three times by parts in log coordinates. The rescaled densities, including their endpoint masses, give
\[
 \|g'\|_1\le 8/w,\quad \|g''\|_1\le16/w^2,\quad \|g'''\|_{\rm TV}\le62/w^3 .
\]
For \(t e^{-ut}g(t)\), the product rule gives a uniform third-derivative total variation less than \(2400\): use \(ce^c,(1+c)e^c,(2+c)e^c,(3+c)e^c\) for the respective factors from \(t e^{-ut}\). The replay certifies that the head derivative budget plus \(2400\sum_{|\gamma|>T}|\gamma|^{-3}\) is below \(1.22\).

By symmetry \(F_0(u)\ge1\), so the center translation can be factored out of the prime-square term as well. On beta GRH,
\[
 \sum_\rho |M(\sigma+u-i\gamma)|-\tfrac12M(\sigma+u)
       \ \le M_0 e^{-cu}\bigl(-0.009+1.22u+24u^2\bigr).      \tag{1}
\]
All numerical estimates in (1) use exact rational intervals, including the logarithms, sine and cosine.

## 4. Effective sign and converse

Apply the [compact prime explicit formula and logarithmic unweighting](grh_chi4_narrow_shifted_window_20261210.md) to \(\sum_p\chi_{-4}(p)\log p\,p^{-2-u}K(X/p)\), integrating \(u\ge0\). The normalized sup bounds are \(\|K\|_\infty/M_0<20\) and \(\|vK'(v)\|_\infty/M_0<220\), from the profile bounds \(\|p_\eta\|_\infty<1,\ \|p_\eta'\|_\infty<4\). For the square correction the logarithmic derivative of \(f(t)=t^{-4-2u}K(X/t^2)\) is then bounded by \(560M_0t^{-4-2u}\); integration with [Axler's unconditional Chebyshev bound](https://math.colgate.edu/~integers/s52/s52.pdf) costs at most \(260M_0 X^{-\sigma-u}/(\log X)^3\) for \(0\le u\le1,\ \log X\ge190\). The higher-power and \(u\ge1\) errors from the prior window proof remain valid (its sup and support bounds are larger). Trivial zeros have nonpositive contribution. Writing \(\ell=\log X\), (1) yields
\[
 \frac{\ell X^\sigma H_K(X)}{M_0}
 \le -0.009(1-c/\ell)(1-e^{-\ell})
       +\frac{1.22}{\ell}+\frac{48}{\ell^2}+\frac{260}{\ell^3}
       +324e^{-\ell/6}+140\ell e^{-\ell/2}.
\]
The negative factor improves and each error decreases beyond 190. At 190 the certified margin exceeds \(1/1000\), even using \(e>2\) in the adverse exponentials.

For the converse use the [beta zero-free-real-axis and integer-sign Landau argument](grh_chi4_table_free_resolvent_window_20261210.md#4-converse-and-archive-route). The derivative of the finite-window prime sum is \(O(X^{-2})\) by the bounded kernel derivative. The kernel multiplier cannot hide an off-line singularity in the detection strip, by section 1. Thus eventual nonpositivity at the prescribed integers implies beta GRH.

This uses a different mechanism from the earlier convolved boxes. [S203's positive two-port approach](../../00-navigation/S203.md) suggested preserving positivity across a replacement kernel. [S229's adjacent-defect calculus](../../00-navigation/S229.md) suggested controlling a perturbation in derivative norms rather than just at sampled ordinates. [S270's exact compiler](../../00-navigation/S270.md) suggested using the hyperbolic form to retain algebraic inputs after the Fourier calculation. No unconditional prime sign or claim about another Dirichlet character is made.
