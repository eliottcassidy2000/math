# Fourth-root Fejér banks: a one-sided jet and a boundary tilt

**PROVED.** Use the same signed complex-zero deficits as in the [physical Fejér explicit formula](grh_fejer_explicit_formula_signed_joint_tail_20261211.md), now at the consecutive heights
\[
 t+\frac{\pi j}{2T},\qquad j=0,\ldots,N,\qquad T=\log X,\qquad N\in\{2m,2m+1\}.
\]
Here \(m\ge1\) is fixed. Let \(u\to\infty\), \(X\sim A u^2(\log u)^{4+2m}\) with \(A>0\), \(v=u^2(\log u)^{3+2m}\), and let \(q\) be an odd prime conductor with \(\log q/(vT)\to\infty\). Choose a primitive character uniformly from either parity, or from both. The rate \(-v^{-1}\log\Pr(\text{all deficits}\ge u)\) converges to
\[
 \sup_{\theta\ge0}\left[\theta-
 \min_{P\in\mathcal P}\frac A2\int_0^1
 \log I_0\!\left(
 \frac{\theta D(-\log y)|P(-\log y/2)|}{2\sqrt{Ay}}
 \right)dy\right].
\]
For \(N=2m\), \(D=(\pi/2)^m\) and \(\mathcal P\) consists of real monic polynomials of degree \(m\) **with the degree-\((m-1)\) coefficient zero**. For \(N=2m+1\), \(D=(\pi/2)^m/\sqrt2\) and there is no lower-coefficient restriction. The cutoff is
\[
 A_*=\left[D\,\min_{P\in\mathcal P}\mathbb E|P(R)|\right]^{-2},\qquad R\sim\Gamma(2,1).
\]
Below \(A_*\) the simultaneous event is eventually impossible. At \(A_*\) its rate at this speed is infinite. The first cutoffs at three through six heights are \(0.10132118,\ 0.73281931,\ 0.00678488,\ 0.11465737\), respectively. One extra height here releases a polynomial constraint, rather than merely changing the leading amplitude as in the [third-root bank](grh_fejer_third_root_microheight_log_hierarchy_20261211.md).

This statement concerns actual complex zeros unconditionally, and becomes an ordinate statement under GRH. It neither proves GRH nor asserts a small conductor budget.

## 1. The missing coefficient is a one-sided physical jet

Write \(\omega=\pi/2\), \(x=-\log y\ge0\), \(z=-i\exp(i\omega x/T)\), \(B=1+z^2\), and \(Q(z)=\sum w_j z^j\) for \(w\) in the simplex. The local overlay is \(Q(z)\). Real coefficients pair the roots \(\pm i\), so maximal cancellation is exactly \(m\). For \(N=2m\) the unique maximal canceler is \(B^m/2^m\): all odd positions sit on the boundary of the simplex. The limiting coefficient of \(x^m\) in \(T^m Q(z)\) is \((-i\omega)^m\), since \(B=-2i\omega x/T+O(x^2/T^2)\).

Expand the even and odd parts in the bases \(B^j\) and \(zB^j\). On a near-minimizing sequence with bounded rescaled jets, their coefficients of \(B^j,zB^j\), for \(j<m\), are \(O(T^{-(m-j)})\). Indeed, at jet order \(j\), the two parity parts are real multiples of perpendicular phases, since the original derivative for a monomial is \(w_\ell(-i)^\ell(i\omega\ell)^j\). Within each parity the basis change on the jets is triangular with nonzero diagonal. In particular the odd top coefficient \(\beta_{m-1}\) has \(\liminf T\beta_{m-1}\ge0\): the sum of the original odd weights is \(2^{m-1}\beta_{m-1}+O(T^{-2})\), and is nonnegative. After division by the leading phase, the term \(zB^{m-1}\) contributes a **nonnegative** real multiple of \(x^{m-1}\); the ratio \((-i)(-2i\omega)^{m-1}/(-i\omega)^m\) is positive. The corresponding even term is purely imaginary after this rotation. The sign uses the physical side \(x\ge0\), not a freely rephased sample.

Conversely, every complex lower jet with degree-\((m-1)\) real part nonnegative is achievable. Set the desired real coefficients in the two triangular bases at the indicated powers of \(T^{-1}\); their limits independently give the two phases at each degree. If the desired odd top jet is strictly positive, the positive multiple of \(zB^{m-1}\) dominates the \(O(T^{-2})\) odd corrections. If this jet is zero, insert a positive multiple \(T^{-3/2}zB^{m-1}\), which still dominates those corrections while vanishing at the measured scale. This works also at \(m=1\), when there are no lower odd corrections. The even coefficients remain positive and final division by \(Q(1)=1+O(T^{-1})\) preserves the limits. Thus the closed limiting cone is exact, not merely a necessary condition.

For \(N=2m+1\), all normalized maximal cancelers are \(2^{-m}B^m((1-\rho)+\rho z)\), \(0\le\rho\le1\). The amplitude \(|(1-\rho)-i\rho|\) is minimized at \(1/2\) with value \(1/\sqrt2\); this canceler is interior and the \(m\) lower complex jets can be set arbitrarily, by the rank-\(2m\) conjugate-root jet map. In both cases rotating the leading coefficient and projecting the polynomial to the real line decreases modulus; the even-degree cone remains feasible under this projection. In \(R=x/2\) the leading factor \(2^m\) cancels \(T^m/(\log u)^m\sim 2^m\).

## 2. Why the one-sided constraint is active

For a fixed positive tilt, the integral of \(\log I_0\) is strictly convex and coercive in the lower real polynomial coefficients for fixed leading coefficient. Coercivity follows by restricting to a compact interval of positive \(R\), using norm equivalence there and \(\log I_0(s)\ge s/2-O(1)\). The same existence argument holds for the weighted \(L^1\) capacity. For either unrestricted problem, at the optimum the sign of \(P\) has a strictly positive weight away from its roots in the first variation against every polynomial of degree \(<m\). For the logarithmic functional this weight includes \(I_1/I_0\) at the positive absolute argument, and for capacity it is the gamma weight. Differentiation is justified by an integrable linear envelope. Fewer than \(m\) positive sign changes would give a lower-degree polynomial with the same sign, contradicting orthogonality. Thus the unrestricted optimum has \(m\) positive simple roots and its degree-\((m-1)\) coefficient is negative.

A minimum on the closed half-space with that coefficient nonnegative must therefore lie on its boundary: an interior point with positive coefficient could move a small distance toward the unrestricted optimum, strictly lowering the value. The unrestricted \(L^1\) optimum is unique, since equality in convexity forces common sign changes. For the constrained zero-coefficient problem the variation against degrees \(<m-1\) gives at least \(m-1\) positive sign changes. When \(m\ge2\) the remaining root must be strictly negative, since the root sum is zero. This also gives uniqueness for the constrained capacity optimizer, by the same equality argument. For \(m=1\) the constrained polynomial is just \(R\).

## 3. Tilted means need not equalize: the inequality is in the needed direction

Rereading [Fiorilli–Miller, §3.1, especially the pre-average explicit formula](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12) emphasizes that the support applies to the entire prime-power multiplier, not a flat prime cutoff. Use its primitive version with the translated Fejér test as in the parent result. The higher prime powers contribute uniformly \(O(1)\) to any deficit. For the prime piece the weights are \((\log p)\log(X/p)/(T^2\sqrt p)\); absolute prime partial summation and \(Q\)'s Taylor remainder give the limiting integrable envelope \(O((1+|\log y|^{m+1})/\sqrt y)\) after multiplication by \(T^m\) on bounded-jet families. Here all raw coefficients are bounded, and Taylor expansion through order \(m\) has an absolute remainder \(O((x/T)^{m+1})\) for real \(x\). On a fixed prime-fraction interval the uniform remainder, equivalence of polynomial norms, and the lower linear bound for \(\log I_0\) bound the rescaled lower jets of minimizing weights, since the exact canceler gives a bounded trial. In particular minimizing sequences have limit weights in the maximal-canceler set. PNT and the integrable envelope then give the minimized limiting cumulant, including the choice \(\rho=1/2\) at odd degree (at every positive tilt the minimum is strictly increasing with the leading amplitude). The same convergence holds for the weighted \(L^1\) capacities along the specified trial jets.

In the finite prime model let \(Y_i\) be the individual prime projections divided by \(u\), and \(C_u(\theta)=v^{-1}\min_w\log\mathbb E\exp(v\theta\sum_i w_iY_i)\). At an exact minimizing weight, differentiating in the direction of the simplex vertex \(i\) gives
\[
 \mathbb E_\theta Y_i\ \ge\ \mathbb E_\theta\sum_jw_jY_j ,
\]
with equality on the support of \(w\). Thus zero weights are harmless for an all-upper-tail event: the unused means are not smaller. The weighted mean is a subgradient of the convex \(C_u\) (minimize a convex function over nonnegative tilt vectors of coordinate sum \(\theta\); the optimal supporting plane has common derivative on the support and no smaller derivative off it). At positive tilts it tends to \(C'(\theta)\) of the displayed limiting cumulant by convex convergence. The latter is differentiable and strictly convex: express the profiles as polynomials of leading coefficient \(\theta\) and allowed free lower coefficients; strict convexity in the entire polynomial and coercivity on compact positive tilt ranges give uniqueness and the envelope derivative. Its slope starts at zero by dominated convergence in a single trial profile and tends to the weighted \(L^1\) capacity \(\sqrt A\,D\min_P\mathbb E|P(R)|\). For the last fact divide by the tilt, use \(\log I_0(s)/s\to1\) for positive \(s\), compactness of monic minimizers at large tilt from the lower linear bound, and domination.

Each independent tilted individual coordinate has variance \(O(u^{-2})\) by square summability of the prime weights. The first two individual moments and normalizer transfer to the actual character tilt by approximating the exponential of the bounded weighted projection to exponential accuracy with Taylor degree \(O(v)\); individual coordinates are deterministically \(O((\log u)^m)\). The orthogonality of primitive characters at either parity matches products of primes because \(q\) dominates \(X^{O(v)}\), with the principal-character subtraction negligible. Thus for an average tilted mean just above one all normalized coordinates exceed one with tilted probability tending to one, while the weighted projection concentrates at its own mean. Changing measure gives the lower bound; the weighted Markov bound gives the upper. Thresholds shifted by \(O(1/u)\) for prime powers have the same rate by squeezing. This proves the joint rate without requiring interior simplex minimizers. Below capacity one in the display's normalization (that is, \(A<A_*\)), a trial minimizing absolute profile already makes the event impossible. At equality, insert the capacity-minimizing profile and use \(I_0(s)\ll e^s/\sqrt{1+s}\) on a compact subinterval where its absolute argument is bounded below times \(\theta\); the logarithmic difference makes the dual rate infinite.

## Archive cues and a next test

[S65](../../00-navigation/S65.md) separates two signed phase channels from the orientation-free count; here retaining even/odd jets makes the missing coefficient visible. [S137](../../00-navigation/S137.md) separates local residue coverage from realizability; the boundary jet really needs the positive small odd baseline. [S237](../../00-navigation/S237.md) retains endpoint side data before compressing a continuation observer; the physical side of the endpoint decides the sign in this problem. These are cues, not equivalences. The next analytic test is a nearby phase \(\pi/2+\kappa/T\): it moves the zero of the linear endpoint factor inside or outside the prime interval and should shift the jet half-space. Do not infer the answer from the on-root formula.

## Numerical replay

The constrained \(m=2\) optimizer is \(R^2-a^2\), where \(a\) is the shape-two gamma median; the unrestricted \(m=2\) roots cut out half the mass for both gamma shapes two and three. Closed gamma identities are checked against direct quadrature.

```js
const F=(j,x)=>{let s=1,t=1;for(let k=1;k<j;k++){t*=x/k;s+=t;}return 1-s*Math.exp(-x);};
const inv=(j,p)=>{let lo=0,hi=70;for(let k=0;k<90;k++){let x=(lo+hi)/2;if(F(j,x)<p)lo=x;else hi=x;}return (lo+hi)/2;};
const d=Math.PI/2, a=inv(2,.5);
let lo=0,hi=a,b,c;
for(let i=0;i<85;i++){b=(lo+hi)/2;c=inv(2,F(2,b)+.5);if(F(3,c)-F(3,b)>.5)hi=b;else lo=b;}
const ms=[2,2-4*F(3,a),6-12*F(4,a),6-12*(F(4,c)-F(4,b))];
const pol=[r=>r,r=>r-a,r=>r*r-a*a,r=>(r-b)*(r-c)];
const out=[];
for(let j=0;j<4;j++){
 let s=0;const h=50/250000;
 for(let i=0;i<250000;i++){const r=(i+.5)*h;s+=h*r*Math.exp(-r)*Math.abs(pol[j](r));}
 if(Math.abs(s-ms[j])>1e-7) throw Error([j,s,ms[j]]);
 const m=1+Math.floor(j/2),D=d**m/(j%2?Math.sqrt(2):1);
 out.push({heights:2*m+1+(j%2),moment:ms[j],cutoff:1/(D*ms[j])**2});
}
console.log(out);
```
