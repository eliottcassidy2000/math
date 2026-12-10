# Marked rational peaks and the critical work law on prime wrap boards

**Proved.** Fix layer depth \(B\ge1\), let \(q\) grow through primes, and sample the shorter nonzero wrap \(1\le r\le(q-1)/2\). Let \(C\) be the maximum attainable cycle count and \(W\) the least number of swaps attaining it. Keep the work mark \(V=2W/(Bq)\). The arithmetic peak measure marked by \(V\) has atoms
\[
       \left(\frac{B}{Bb+j},\,\frac{2j}{Bb+j}\right)
       \quad (b\ge1,\ 1\le j\le Bb,\ (b,j)=1)
\]
of mass two each, including equal atoms with multiplicity. More precisely this is the vague limit of \(q\,\mathrm{Law}(C/q,V)\) on \((0,1]\times[0,1]\). If instead one conditions on shallow wraps \(r>B\), omit \(b=1\). Although this law is discrete, the work mark of its \(p\)-th cycle-moment measure becomes uniform as \(p\downarrow2\). The analytic residue is \((B/\zeta(2))\,dv\), matching the uniform work coordinate of the [extreme Haar law](hamilton_shallow_wrap_joint_work_cycle_tail_20261210/README.md).

This marks the [univariate rational peak measure](gauss_shallow_wrap_moment_transition_20261210.md), not a new formula for the unmarked variance. The [mixed Mellin chart](hamilton_shallow_wrap_mixed_mellin_beta_bias_20261210.md) gives continuous mixed moments and finite-grid matching for integer work powers; here the marked atoms and their critical pole give a separate connection between those scales.

## 1. Exact placement of the work mark

The [arithmetical capture calculation](hamilton_shallow_wrap_joint_work_cycle_tail_20261210/README.md#uniform-arithmetic-placement-in-the-capture-range) gives a short primitive cycle type of length \(b\) and displacement magnitude \(j\), then an opposite companion \((\ell,-k)\) in integer length/displacement coordinates after reflecting signs. The determinant relation is \(b k+j\ell=q\), and the companion is the first admissible congruence class point with \(B\ell-k\ge0\). This excess lies in \([0,Bb+j)\). Hence
\[
 k=\frac{Bq}{Bb+j}-\frac{j(B\ell-k)}{Bb+j}.
\]
In the capture range the two types are adjacent on the exposing edge. Therefore \(C=j+k\), and the [minimum-work certificate](hamilton_shallow_wrap_minimum_swap_work_20261210.md) gives \(W=jk\). This yields, uniformly there,
\[
 \left|C-\frac{Bq}{Bb+j}\right|\le j,\qquad
 \left|V-\frac{2j}{Bb+j}\right|\le\frac{2j^2}{Bq}.
\]
For \(b=1\) the deep formula at \(r=j\le B\) gives the same limits directly: \(L=\lceil q/(B+j)\rceil\), \(C=q-j(L-1)\), \(W=j(q-jL)\).

When \(C/q\ge\epsilon>0\), the shortest cone denominator satisfies \(b\le1/\epsilon\), since every cycle has length at least \(b\). The bounded-denominator resonances are disjoint for sufficiently large \(q\); for each fixed coprime \((b,j)\) and each sign there is one captured full-grid residue, because \(qa\equiv\pm j\bmod b\) picks one reduced numerator. Reflection to the shorter interval preserves both coordinates, giving the mass two also in the stated sampling convention. This proves vague convergence. In addition, \(C/q\le1/b\) and there are \(O_B(b)\) captures at denominator \(b\). Consequently for every real \(p>2\) and bounded continuous \(f\),
\[
 \lim_{q\to\infty}\frac{\mathbb E[C^p f(V)]}{q^{p-1}}
     =\Lambda_{B,f}(p)
     =2\sum_{b\ge1}\sum_{\substack{1\le j\le Bb\\(b,j)=1}}
          \left(\frac{B}{Bb+j}\right)^p f\!\left(\frac{2j}{Bb+j}\right).
\]
The uniform tail bound is \(O_B(\sum_{b>D} b^{1-p})\). This is the supercritical regime; it does not replace the Haar law at fixed normalized thresholds.

## 2. The mark has a uniform critical residue

Write \(h=Bb+j\), \(\bar f=\int_0^1 f(v)\,dv\), and
\[
 m_{B,h}(f)=\sum_{\substack{h/(2B)\le b<h/B\\(b,h)=1}}
                    f(2-2Bb/h).
\]
For Lipschitz \(f\), Möbius inversion and a one-dimensional Riemann sum give
\[
 m_{B,h}(f)=\frac{\varphi(h)}{2B}\bar f+O_{B,f}(\tau(h)).
\]
Indeed after imposing \(d\mid b\) for each \(d\mid h\), the work coordinate is an equally spaced grid spanning \((0,1]\); its counting discrepancy against a bounded-variation weight is \(O(\|f\|_\infty+\mathrm{Var}(f))\), uniformly in \(d,h\). Define the convergent arithmetic functional
\[
 A_B[f]= 2B\sum_{h\ge1}
      \frac{m_{B,h}(f)-\varphi(h)\bar f/(2B)}{h^2}.
\]
The series remains differentiable at exponent two since \(\sum_h\tau(h)\log h/h^2<\infty\). Using \(\sum\varphi(h)h^{-p}=\zeta(p-1)/\zeta(p)\) and the factor \(B^p\) gives
\[
 \Lambda_{B,f}(2+\epsilon)=
 \frac{B\bar f}{\zeta(2)\epsilon}
 + B\bar f\left(\frac{\log B+\gamma}{\zeta(2)}
                   -\frac{\zeta'(2)}{\zeta(2)^2}\right)
 + B A_B[f]+O_{B,f}(\epsilon).
\]
In particular the normalized \(p\)-biased work law among rational peaks satisfies
\[
 \frac{\Lambda_{B,f}(2+\epsilon)}{\Lambda_{B,1}(2+\epsilon)}
     =\bar f+\epsilon\zeta(2)(A_B[f]-\bar f A_B[1])
           +O_{B,f}(\epsilon^2).
\]
Approximation extends the weak uniform limit and residue to all continuous \(f\). These expansions describe the \(q\to\infty\) supercritical measures before \(p\downarrow2\), not a uniform statement with \(p=p(q)\).

## 3. Linear work: finite Hurwitz sum at every depth

For \(f(v)=v\) there is no need to leave \(A_B[v]\) as an infinite coprime sum. Put \(x=h/(2B)\), \(\alpha_h=\lceil x\rceil-x\), \(\beta_h=\lceil 2x\rceil-2x\), which both depend only on \(h\bmod 2B\). The unrestricted weighted interval sum is
\[
 F_h=\sum_{x\le b<2x}(2-b/x)
      =\frac{x}{2}+\frac12-\alpha_h
          +\frac{(\beta_h-\alpha_h)(1-\alpha_h-\beta_h)}{2x}.
\]
This follows by counting \(\lceil2x\rceil-\lceil x\rceil\) terms and taking their arithmetic mean. Dividing \(b,h\) by a common divisor preserves the weight, so \(m_{B,h}(v)=(\mu*F)(h)\). The main term \(h/(4B)\) convolves to \(\varphi(h)/(4B)\). Summing the periodic remainder, first over divisors and then residue classes, gives the exact finite formula
\[
 A_B[v]=\frac{2B}{\zeta(2)}
 \left[
 \frac1{(2B)^2}\sum_{r=1}^{2B}(\tfrac12-\alpha_r)\,
             \zeta\!\left(2,\tfrac r{2B}\right)
 +\frac{B}{(2B)^3}\sum_{r=1}^{2B}
      (\beta_r-\alpha_r)(1-\alpha_r-\beta_r)
             \zeta\!\left(3,\tfrac r{2B}\right)
 \right].
\]
If restricting to shallow wraps, subtract \(2B\sum_{j=1}^B 2j/(B+j)^3\). This is the arithmetic constant in the marked critical finite-grid expansion as well as the regular part of the supercritical pole. In the nonzero, unconditioned convention at \(B=1\), it is \(1/4-7\zeta(3)/(16\zeta(2))\); also \(A_1[1]=-3/4\) by the known totient regrouping. Thus the work mean in the normalized rational-peak measure has the right derivative
\[
 \left.\frac{d}{dp}\frac{\Lambda_{1,v}(p)}{\Lambda_{1,1}(p)}\right|_{2+}
         =\frac58\zeta(2)-\frac7{16}\zeta(3)>0 .
\]
In the shallow-only convention the derivative is instead \(3\zeta(2)/8-7\zeta(3)/16>0\). The limiting work mark is uniform at the pole, but becomes biased toward greater work immediately on the rational-peak side.

The [replay](../../04-computation/experiments/hamilton_shallow_wrap_marked_critical_matching_20261210.js) checks 11,328 exact integer companions and 400 marked Dirichlet coefficients. Its separate small-grid hull pass reproduces the earlier one-layer critical normalization including deep wraps as a cross-check. The [S250 boundary readouts](../../00-navigation/S250.md) suggested retaining a boundary mark after quotienting; the [Dirichlet narrow-window budget](grh_narrow_window_semicircle_spectral_budget_20261210.md) suggests separating a continuum density from an atomic readout at another scale; the [earlier minimum-work certificate](hamilton_shallow_wrap_minimum_swap_work_20261210.md) identifies the mark from the two forced cycle types.
