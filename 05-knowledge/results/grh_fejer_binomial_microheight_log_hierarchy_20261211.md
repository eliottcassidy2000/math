# Alternating microscopic Fejér heights give an arbitrary logarithmic hierarchy

Fix an integer \(m\ge1\). Use the \(m+1\) **signed physical** Fejér deficits of the [explicit-formula test](grh_fejer_explicit_formula_signed_joint_tail_20261211.md) at
\[
                     t+j\pi/T,\qquad j=0,\ldots,m,\qquad T=\log X.
\]
Each successive height changes the sign of the endpoint-prime contribution. Binomial positive weights cancel that endpoint phase to order \(m\). Hence simultaneous positive deficits of size \(u\) no longer fit the log-four scale, or even any scale \(X=o(u^2(\log u)^{4+2m})\). At
\[
       X\sim A u^2(\log u)^{4+2m},\qquad v=u^2(\log u)^{3+2m},
\]
the speed-\(v\) joint rate for actual primitive characters has the following formula. As before use odd prime conductors with \(\log q/(vT)\to\infty\), any primitive parity family or both, and arbitrary deterministic \(t\). The test uses complex zero locations unconditionally, not a proof of GRH.

Let \(\mathcal P_m\) be the real monic polynomials of degree \(m\) having the parity of \(m\). Set
\[
 \Psi_P(\theta)=\frac A2\int_0^1 \log I_0\!\left(
 \frac{\theta\pi^m(-\log y)|P(-\log y/2)|}{2^{m+1}\sqrt{Ay}}\right)\,dy .
\]
The rate is \(\sup_{\theta\ge0}[\theta-\min_{P\in\mathcal P_m}\Psi_P(\theta)]\). The cutoff is
\[
 A_*=\left[(\pi/2)^m\min_{P\in\mathcal P_m}\mathbf E|P(R)|\right]^{-2},
                  \qquad R\sim\mathrm{Gamma}(2,1).
\]
The event is eventually impossible below the cutoff and has infinite rate at equality. In particular three heights at \(0,\pi/T,2\pi/T\) have a **log-eight** scale with cutoff \(0.00678488\ldots\), and four heights have a **log-ten** scale with cutoff \(0.000214819\ldots\). These are different height banks from the [regular-triangle signed triple](grh_fejer_microscopic_signed_triple_convex_balance_20261211.md), which cancels only to first order.

## Binomial weights are the unique limiting canceller

At \(p/X=y\), a convex weight vector gives multiplier \(P_w(z)=\sum w_jz^j\) evaluated at \(z=-e^{-i\pi\log y/T}\). The normalized nonnegative binomial weights give \(P_w(z)=2^{-m}(1+z)^m\). Expand a general polynomial as \(\sum c_\ell (1+z)^\ell\), and set \(b_\ell=T^{m-\ell}c_\ell\) for \(\ell=0,\ldots,m\). For bounded \(b_\ell\), normalization \(P_w(1)=1\) forces \(b_m\to2^{-m}\). Every fixed vector of lower coefficients is available: choose \(c_\ell=b_\ell T^{-(m-\ell)}\) for \(\ell<m\), then solve \(P_w(1)=1\) for \(c_m\); the resulting weights converge to strictly positive binomial weights. On compact \(y\)-intervals the scaled multiplier tends to \(\sum b_\ell (i\pi\log y)^\ell\).

The actual Fejér multiplier gives the factor \((-\log y)/(2^{m+1}\sqrt{Ay})\), as \(T\sim2\log u\). Small \(y\) is bounded uniformly for bounded \(b\) by the integral of \((1+|\log y|^{m+1})/\sqrt y\) over a small endpoint interval, or its prime partial-summation analogue. Prime powers still contribute \(O(1)\) unnormalized. After multiplication by a unit phase, the leading term is \(\pi^m r^m\) at \(r=-\log y/2\). Lower coefficients of opposite parity are purely imaginary and can only increase the magnitudes; set them all to zero. The remaining real polynomial is \(\pi^m P(r)\). The binomial trial also bounds the full average's amplitude by \(O(\sqrt X/(uT^{m+2}))\), proving impossibility below the scale before constants are optimized.

The finite-\(u\) independent minimizers have bounded \(b\) on compact positive tilt ranges. On a fixed interior range of \(y\)'s, the functions \([T(1+z)]^\ell\) converge uniformly to \((i\pi\log y)^\ell\). The integral norm there controls every coefficient, uniformly for large \(T\), by finite-dimensional norm equivalence; the analogous normalized prime sum does too (normalize the coefficient vector to unit size and use compactness and the prime estimate). Since \(\log I_0(s)\ge s/2-O(1)\), unbounded scaled coefficients cannot compete with the binomial trial. This also proves that all optimizing simplex weights are interior eventually. Convergence to the stated continuum minimization follows from the compact endpoint envelopes.

## From a mean projection to the joint signed event

The proof of the [balanced signed triple](grh_fejer_microscopic_signed_triple_convex_balance_20261211.md) applies with an arbitrary fixed number of coordinates. Interior minimization equalizes their individual means under the finite-\(u\) independent tilt exactly. Each tilted variance is \(O(u^{-2})\) by the square-weight bound. The optimizing mean has bounded amplitude; each unaveraged coordinate has only \(O((\log u)^m)\) deterministic amplitude. Taylor matching for the mean tilt and for its products with each coordinate and its square therefore transfers the balanced means and vanishing variances to the actual character family. The conductor hypothesis covers the degree-\(O(v)\) Taylor approximant plus two degrees. No tilt of an individual coordinate at fixed speed-\(v\) strength is needed.

As in that proof, the minimized cumulant is differentiable and strictly convex for positive tilt: use jointly convex variables \(\theta\) and the lower coefficients of \(\theta P\), with strict convexity in the differing leading coefficient. Its slope starts at zero and ends at the minimum amplitude norm, by uniform coefficient coercivity and \(s^{-1}\log I_0(s)\to1\). Upper-bound the joint event by any chosen mean; for the lower bound tilt at a mean just above one and use simultaneous concentration. At the minimum amplitude's equality, the Bessel logarithmic prefactor forces infinite dual rate.

## The real optimization and its first three cases

With \(r=-\log y/2\) the deterministic capacity is \(\sqrt A(\pi/2)^m\,\mathbf E|P(R)|\) at shape-two gamma \(R\), giving the cutoff. For \(m=2k\) write \(P(r)=p(r^2)\); the weighted monic \(L^1\) problem for \(p\) has density \(e^{-\sqrt x}/2\) on \(x>0\). For \(m=2k+1\), write \(P(r)=r p(r^2)\) and the density becomes \(\sqrt x\,e^{-\sqrt x}/2\). Constants multiplying these densities do not affect the minimizers.

In either minimization the monic minimizer exists by norm coercivity and its sign is orthogonal to every polynomial of degree \(<k\) under that measure. Thus it has \(k\) distinct positive simple roots: otherwise the product of factors at its positive sign changes would be a degree-\(<k\) test of constant nonzero integrand sign. Uniqueness follows by equality in the triangle inequality if two minimizers coexist; their signs must agree almost everywhere, hence their \(k\) roots coincide. For \(m=1\) there are no free coefficients, giving the earlier \(1/\pi^2\). For \(m=2\), the optimal root in the \(x\) variable is the square of the shape-two gamma median. For \(m=3\), use the shape-three median, because the extra factor \(r\) weights the shape-two density. The replay independently integrates these cases and gives the stated constants.

This is a hierarchy for the specified banks and actual fixed analytic test, not an optimization over all kernels or height arrangements.

```js
function median(shape){
 function tail(x){let z=1,t=1;for(let k=1;k<shape;k++){t*=x/k;z+=t;}return Math.exp(-x)*z;}
 let a=0,b=20;for(let k=0;k<70;k++){let c=(a+b)/2;if(tail(c)>.5)a=c;else b=c;}return (a+b)/2;
}
for(const m of [1,2,3]){
 const c=m===1?0:median(m===2?2:3),a=c*c;
 let I=0;const N=400000,h=50/N;
 for(let i=0;i<N;i++){let r=(i+.5)*h;let p=m===1?r:m===2?r*r-a:r*(r*r-a);I+=r*Math.exp(-r)*Math.abs(p)*h;}
 if(m===1&&Math.abs(I-2)>1e-6)throw Error('linear');
 if(m===2&&Math.abs(I-(a-6+2*Math.exp(-c)*(2*a+6*c+6)))>1e-6)throw Error('quadratic');
 console.log({m,c,moment:I,cutoff:((Math.PI/2)**m*I)**-2});
}
```
