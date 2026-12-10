# The switch rate and the last change at the critical totient penalty

2026-12-10. [Gauss's limiting penalty envelope](https://github.com/eliottcassidy2000/math/commit/048fe037726a78ca69adef43aa4a4938c25f52d4) has switch rate 1/2 on the log clock before finite-size effects. The [sample-size critical model](totient_clock_critical_penalty_extreme_law_20261210.md), whose price/reward approximation Euler transferred to prime cylinders, has a different envelope. It has a finite last switch and an exact interpolation of the switch intensity.

Write λ=e^{-γ}. The points (v,e) form a Poisson process on v,e≥0 with intensity λ dv e^{-e}de (candidate time has already been integrated over [0,1]). At penalty c>0 compare affine scores e−cv. Then
\[
 \frac{d}{dc}\,\mathbf E\,\#\{\text{switches up to }c\}
 =\frac{1-e^{-\lambda/c}}{2c},
\]
where the left hand side means the local intensity measure on intervals bounded away from zero, since the raw count down to zero need not be finite. The expected number of switches **after** c is
\[
             \frac12\int_0^{\lambda/c}\frac{1-e^{-s}}s\,ds.
\]
Writing C_last for the last switch (or zero if there is none), the full CDF is
\[
       \Pr(C_{\rm last}\le c)=\frac{1-e^{-\lambda/c}}{\lambda/c}.
\]

## Pair crossing calculation

For any c>0, the mean number of lines above h is \(A F(e^h)\), where \(A=\lambda/c\), \(F(e^h)=e^{-h}\) for h≥0, and \(F(e^h)=1-h\) for h<0. Thus the probability of no other line above an intersection at (c,h) is \(\exp(-A F(e^h))\). Almost surely there are no triple crossings; on a compact positive penalty interval the active envelope is attained among finitely many lines, by the same exponential tail bound as in the critical model. A top pair crossing counts exactly one switch.

For the two marked lines choose \(v_1<v_2\); this counts each pair once. If their intersection is (c,h), then \(e_i=h+cv_i\), and the Jacobian of \((c,h)\mapsto(e_1,e_2)\) is \(v_2-v_1\). Their joint Poisson intensity times the void probability, indexed by c, is therefore
\[
 \lambda^2\int (v_2-v_1)e^{-2h-c(v_1+v_2)}
        e^{-A F(e^h)}\, dv_1\,dv_2\,dh
\]
with both \(v_i\ge\max(0,-h/c)\). Put \(x_i=cv_i\). Integration in x first gives \(e^{-2\max(0,-h)}/2\), because
\(\int_{0<x_1<x_2}(x_2-x_1)e^{-x_1-x_2}dx_1dx_2=1/2\).
The remaining h-integral has two parts:
\[
 \int_{-\infty}^0 e^{-A(1-h)}dh=\frac{e^{-A}}A,\qquad
 \int_0^\infty e^{-2h}e^{-A e^{-h}}dh
          =\frac{1-(1+A)e^{-A}}{A^2}.
\]
The sum is \((1-e^{-A})/A^2\). With the factor \(\lambda^2/(2c^3)\) this is the claimed intensity. Thus on log penalty the rate tends to 1/2 as c decreases to zero and tends to zero as c grows. Integrating from c to infinity yields the finite tail mean.

## The terminal winning line

Almost surely there is a unique least v, call it \(v_0\), and its height \(e_0\) is an independent mean-one exponential. Conditional on that point, all competitors at v>v_0 have the original shifted Poisson law. At penalty c the expected number of competitors above this line is
\(\lambda\int_0^\infty e^{-(e_0+cx)}dx=\lambda e^{-e_0}/c\).
Once the least-v line wins, it wins at every larger penalty; each other line is individually less steep in the relevant direction only if its v were smaller, which is excluded. The expectation of that void probability over uniform \(e^{-e_0}\in(0,1)\) gives the CDF. It tends to one as c grows, proving finiteness directly as well.

The compact positive-interval switch law also follows for the finite clock after rescaling θ by N: on a bounded marked set there are finitely many generic lines, their coefficients converge, and upper crossings are unchanged under small perturbations except on a null set of endpoint or multiple ties. The old tail bound for the smallest penalty in the interval lets the marked truncation grow. The statement here is convergence in distribution on compact intervals and the intensity in the limiting process, not convergence of all finite-sample expectations or a result on true ball masses. Euler's uniform price/reward comparison similarly transfers the compact process to actual prime-cylinder scores: their slopes and intercepts in c are stable to o(1) after the early indices are removed.
