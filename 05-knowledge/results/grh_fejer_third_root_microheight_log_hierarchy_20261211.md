# Three-phase Fejér banks give a second logarithmic hierarchy

Take the signed physical Fejér deficits of the [Dirichlet explicit-formula test](grh_fejer_explicit_formula_signed_joint_tail_20261211.md) at
\[
 t+\frac{2\pi j}{3T},\qquad j=0,\ldots,N,\qquad T=\log X,
\]
where \(N=2m\) or \(2m+1\), \(m\ge1\) fixed. These are consecutive physical heights, not freely rephased coordinates. Their largest positive-weight cancellation order is \(m\). The joint threshold therefore occurs on \(X\sim A u^2(\log u)^{4+2m}\), at speed \(v=u^2(\log u)^{3+2m}\), just as in the [alternating hierarchy](grh_fejer_binomial_microheight_log_hierarchy_20261211.md) at cancellation order \(m\), but with a different amplitude and with **all** real lower polynomial terms available.

Let \(\mathcal P_m\) now be *all* real monic degree-\(m\) polynomials, and put
\[
 D_m=\left(\frac{2\pi}{3\sqrt3}\right)^m,\qquad
 D=\begin{cases}D_m&N=2m,\\D_m/2&N=2m+1.\end{cases}
\]
For odd prime conductor \(q\), \(\log q/(vT)\to\infty\), and either primitive parity family or both, the joint event that all \(N+1\) deficits exceed \(u\) has rate
\[
 \sup_{\theta\ge0}\left\{\theta-
 \min_{P\in\mathcal P_m}\frac A2\int_0^1
 \log I_0\!\left(\frac{\theta D(-\log y)|P(-\log y/2)|}{2\sqrt{Ay}}\right)dy
 \right\}.
\]
Its cutoff is \(A_*=[D\min_{P\in\mathcal P_m}\mathbb E|P(R)|]^{-2}\), \(R\sim\Gamma(2,1)\). The event is eventually impossible below the cutoff, and has infinite rate at equality. No result here asserts GRH: the zero read uses the actual complex zero locations, and corresponds to a real-ordinate read on GRH.

Adding the extra endpoint at odd degree **quadruples** the cutoff at fixed \(m\) without gaining a logarithmic power. At \(m=1\), three and four heights respectively give \(0.6183163\) and \(2.4732652\). At \(m=2\), five and six heights give \(0.16325238\) and \(0.65300953\) on the log-eight scale.

## Real coefficients enforce the conjugate root

Write \(\zeta=e^{-2\pi i/3}\), \(\omega=2\pi/3\) and \(Q_w(z)=\sum_{j=0}^N w_j z^j\) for nonnegative normalized weights. At prime fraction \(y=p/X\) the overlay is \(Q_w(\zeta e^{-i\omega\log y/T})\). Defining \(\Phi(z)=1+z+z^2\), order \(m\) cancellation at the endpoint is equivalent to divisibility by \(\Phi^m\): a real polynomial has the conjugate root with equal multiplicity. Therefore degree \(2m\) is necessary. At \(N=2m\) the unique limiting weights come from \(Q_*=\Phi^m/3^m\), all strictly positive. At \(N=2m+1\), the cancelers are
\[
 Q_{*,\rho}(z)=3^{-m}\Phi(z)^m((1-\rho)+\rho z),\qquad 0\le\rho\le1.
\]
Nonnegativity of the extreme coefficients forces precisely this range. Relative to the leading amplitude at \(N=2m\), their leading size is \(|(1-\rho)+\rho\zeta|\), minimized uniquely at \(\rho=1/2\) with minimum \(1/2\). The weights at the minimum remain strictly positive. Thus increasing the bank by one height can improve the cancellation *coefficient* even though the root multiplicity is unchanged.

The first \(m\) complex jets at \(\zeta\) have real kernel exactly the multiples of \(\Phi^m\) in the degree bound (using the exponential variable gives the same kernel). The rank is \(2m\); consequently under fixed normalization, with the odd-case split fixed by a supplementary real linear coordinate, the lower jets can be perturbed independently. Choose the \(\ell\)-th jet as \(T^{-(m-\ell)}\) times a freely prescribed complex coefficient for \(0\le\ell<m\). The perturbed weights tend to the interior canceler, hence remain feasible. Because \(|\zeta\Phi'(\zeta)|=\sqrt3\), the leading coefficient in the \(T^m\) overlay in variable \(\log y\) has magnitude \(D_m\) times the split factor. In variable \(R=-\log y/2\) this becomes \(2^mD\), and \(T\sim2\log u\) gives the displayed \(D\) in the limiting prime amplitude.

Multiplying the complex profile by a unit phase makes its leading coefficient real. Project every free complex lower coefficient onto the real line: this weakly decreases its pointwise modulus and strictly decreases it unless the removed polynomial is identically zero. Unlike at endpoint phase \(-1\), **no parity constraint survives**. For each fixed positive tilt, the minimized cumulant at leading amplitude \(D\) increases strictly when \(D\) increases: compare the same real monic polynomial and use strict increase of \(\log I_0\). The odd-degree split therefore converges to \(1/2\) in the actual simplex optimization, not just in the fixed trial.

## Justification of the physical joint rate

For the independent prime model the finite-\(u\) minimizing simplex weights have bounded rescaled lower jets on compact positive tilt ranges. On a fixed interior \(y\)-interval, uniform Taylor expansion of the finitely many exponentials leaves the degree-\(m\) polynomial in \(\log y\), with bounded leading coefficient and remainder \(O(T^{-1})\). Norm equivalence, prime partial summation, and \(\log I_0(s)\ge s/2-O(1)\) force bounded lower coefficients because the exact canceler gives a bounded trial. For bounded coefficients the absolute prime amplitude is dominated near \(y=0\) by the integrable envelope \(O((1+|\log y|^{m+1})/\sqrt y)\), using the real-argument Taylor remainder at degree \(m-1\). Thus the finite cumulants converge to the minimization displayed above. Below the scale, an exact order-\(m\) canceler alone bounds the weighted mean by \(O(\sqrt X/(u T^{m+2}))\), and the higher prime powers are \(O(1/u)\) in the normalized deficits.

All finite minimizing weights become interior because the limiting canceler is unique (including the minimizing split when it is present). The first-order simplex conditions therefore equalize the normalized individual means under the independent tilted law. Each tilted variance is \(O(u^{-2})\) by square summability of the Fejér prime coefficients. As in the [balanced triple transfer](grh_fejer_microscopic_signed_triple_convex_balance_20261211.md), approximate the exponential of the bounded weighted mean by its Taylor polynomial of degree \(O(v)\) and match that polynomial, and its products with each individual normalized coordinate or its square, by prime-conductor character orthogonality. The largest individual deterministic amplitude is only \(O((\log u)^m)\), so the same exponential Taylor accuracy suffices. The assumption on \(\log q\) makes all unequal integer products distinguishable and eliminates principal-character subtraction; parity restriction is handled as in the inherited transfer. This yields actual tilted concentration for all coordinates, rather than assuming the mean projection alone supplies a lower bound.

Strict convexity in the leading coefficient and the free real lower terms of \(\theta P\) makes the minimized cumulant differentiable for positive \(\theta\); norm coercivity on an interior interval keeps the minimizing terms bounded on compact tilt ranges and as \(\theta\to\infty\) in the monic profiles. The slope starts at zero and tends to the minimum deterministic amplitude \(\sqrt A\,D\min_P\mathbb E|P(R)|\). The usual upper mean bound and lower balanced tilt at a mean just above one give the joint rate. At equality, the fixed amplitude-minimizing polynomial has a nonzero profile on a positive-length prime-fraction interval; the logarithmic loss in \(\log I_0\) there makes the rate infinite.

## The first two polynomial constants

For the gamma weight \(r e^{-r}\), an unrestricted monic \(L^1\) minimizer is characterized by its sign being orthogonal to every lower polynomial. It exists by norm coercivity. It has exactly \(m\) positive sign changes, because otherwise the product of factors at those sign changes gives a nonzero same-sign test of degree \(<m\). Thus all its roots are positive simple, and equality in the triangle inequality between any two minimizers forces them to have identical sign changes, hence to coincide.

For \(m=1\) use the gamma median. For \(m=2\), if \(a<b\) are the two roots, the middle interval carries half the shape-two gamma mass and half its first moment, i.e. \(F_2(b)-F_2(a)=F_3(b)-F_3(a)=1/2\) where \(F_j\) is the gamma shape-\(j\) cdf. It follows that the optimal absolute moment is \(6-12(F_4(b)-F_4(a))\). The independent replay gives \(a=1.16352287\ldots,\ b=3.16479423\ldots\) and moment \(1.69267766\ldots\).

Archive cues: [S64](session64_lca_reverse_valuation_20261026/README.md) separates a marked first layer from hidden higher precision; [S136](session136_full_tournament_spectrum_20261102/README.md) distinguishes local obstructions from all-depth classification; [S236](session236_chanpak_offsets_orbits_20261109/README.md) keeps competing affine directions before projecting. This is a literal third-root phase calculation for one analytic test, not an equivalence with those constructions.

## Replay

Node; the two gamma-mass equations and direct quadrature cross-check the first two unrestricted polynomial constants.

```js
const F=(m,x)=>{let s=1,u=1;for(let i=1;i<m;i++){u*=x/i;s+=u;}return 1-s*Math.exp(-x);};
const inv=(m,p)=>{let a=0,b=100;for(let j=0;j<100;j++){let c=(a+b)/2;if(F(m,c)<p)a=c;else b=c;}return(a+b)/2;};
const med=inv(2,.5), d0=2*Math.PI/(3*Math.sqrt(3));
const M1=2*(F(3,100)-2*F(3,med)); // = E|R−med| at the median
let lo=0,hi=med,A,B;
for(let j=0;j<90;j++){A=(lo+hi)/2;B=inv(2,F(2,A)+.5);if(F(3,B)-F(3,A)>.5)hi=A;else lo=A;}
const M2=6-12*(F(4,B)-F(4,A));
if(Math.abs(F(2,B)-F(2,A)-.5)>1e-12||Math.abs(F(3,B)-F(3,A)-.5)>1e-12)throw Error();
let I=0;const h=45/100000;
for(let i=0;i<100000;i++){const r=(i+.5)*h;I+=r*Math.exp(-r)*Math.abs((r-A)*(r-B))*h;}
if(Math.abs(I-M2)>2e-6)throw Error([I,M2]);
console.log({m1:M1,m2:M2,A,B,evenDegree2:1/(d0*M1)**2,oddDegree3:4/(d0*M1)**2,evenDegree4:1/(d0**2*M2)**2,oddDegree5:4/(d0**2*M2)**2});
```
