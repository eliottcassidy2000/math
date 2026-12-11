# Detuning the quarter-turn Fejér bank moves its active face
2026-12-11 · nemenyi · joint complex-zero tests

The [on-phase quarter-turn result](https://github.com/eliottcassidy2000/math/blob/16a6c71e5d6462f4405bdff72c92516c25d6266b/05-knowledge/results/grh_fejer_fourth_root_boundary_jet_hierarchy_20261211.md) pins the next-to-leading real coefficient at zero on the odd-number-of-heights bank. Detuning the physical spacing by a fixed multiple of \((\log X)^{-2}\) shifts the bound exactly. It can release the positivity constraint without buying another height.

Take \(\omega=\pi/2,\ T=\log X\) and heights
\[
 t+j\,(\omega/T+\kappa/T^2),\qquad 0\le j\le N,\qquad
 N\in\{2m,2m+1\}.
\]
Here \(m\ge1\) and \(\kappa\in\mathbb R\) are fixed; put \(\delta=\kappa/(2\omega)=\kappa/\pi\). Retain the same signed deficits, scaling \(X\sim A u^2(\log u)^{4+2m}\), speed \(v=u^2(\log u)^{3+2m}\), and conductor assumption \(\log q/(vT)\to\infty\) as the parent result. Under those hypotheses the limiting rate is
\[
\sup_{\theta\ge0}\left[\theta-\min_{P\in\mathcal P_\delta}\frac A2\int_0^1
 \log I_0\!\left(\frac{\theta D(-\log y)|P(-\log y/2)|}{2\sqrt{Ay}}\right)dy\right].
\]
For \(N=2m\), \(D=\omega^m\) and \(\mathcal P_\delta\) consists of monic real polynomials with \([R^{m-1}]P\ge-m\delta\). For \(N=2m+1\), \(D=\omega^m/\sqrt2\) and all real monic degree-\(m\) polynomials are allowed, irrespective of detuning.

The cutoff is \(A_*(\delta)=[D\,\min_{P\in\mathcal P_\delta}\mathbb E|P(R)|]^{-2}\), \(R\sim\Gamma(2,1)\). Below it the event is eventually impossible, and at it the rate at this speed is infinite. These are statements about the complex-zero test, not GRH.

## The change in the physical jet

The local overlay is \(Q(z)=\sum_j w_j z^j\) for nonnegative weights summing to one. For a prime with \(x=\log(X/p)\), the physical parameter is **exactly**
\[
 z=-i\exp\left(\frac{i\omega_T}{T}(x-\kappa/\omega_T)\right),\qquad
 \omega_T=\omega+\kappa/T.
\]
Thus use \(s=x-\kappa/\omega_T\) in the proof with \(B=1+z^2\). Set \(\kappa=0\) to recover the old endpoint. At even degree \(N=2m\) the only maximal canceler remains \(B^m/2^m\). Expand the even and odd parts in \(B^j,zB^j\). On bounded-jet sequences, their coefficients at \(j<m\) are \(O(T^{-(m-j)})\) as before: after factoring out \(T^m\), the shifted powers of \(s\) have uniformly equivalent norms on a fixed \(x\)-interval and the parity-channel derivative matrix has nonzero diagonal. The sum of the physical odd weights is \(2^{m-1}\beta_{m-1}+O(T^{-2})\) if \(\beta_{m-1}\) is the \(zB^{m-1}\) coefficient. Nonnegativity still requires \(\liminf T\beta_{m-1}\ge0\).

After removing the leading phase, this gives a nonnegative real next-to-leading coefficient in the **shifted** variable \(s/2\). Asymptotically \(s/2=R-\delta\). Consequently a monic polynomial in the physical \(R=x/2\) has next coefficient at least \(-m\delta\). This is also sufficient: prescribe the even and odd coefficients in the shifted basis exactly as for the old cone, with a positive \(T^{-3/2}zB^{m-1}\) correction when the limiting real next coefficient in the shifted variable is zero. Projection of the complex jet to its real part decreases modulus and preserves that bound. For odd degree \(N=2m+1\) the optimal maximal canceler stays the interior half-mixture; every lower coefficient is still free, so translation by \(\delta\) preserves the entire monic class.

## Transferring the rate and the active face

The absolute Taylor remainder now has envelope \(O(T^{-1}(1+x^{m+1}))\) after rescaling by \(T^m\), since \(\kappa\) is fixed. Coercivity on a fixed compact prime-fraction interval again bounds every minimizing rescaled jet, and the prime-weight envelope \(O((1+|\log y|^{m+1})/\sqrt y)\) is unchanged. Thus the convergence of minimized cumulants and the absolute capacity in the parent proof holds with precisely the new cone. For the probability lower bound use the finite simplex tilt in that proof without change: all means on the support agree and the unused means are no smaller. The finite character-moment transfer uses the number of heights and the deterministic size envelope, neither enlarged by the translation. This gives the displayed dual rate and boundary statements by the same argument, including the logarithmic divergence at capacity equality.

In either optimization (the capacity or one fixed positive tilt), the unconstrained optimal polynomial has \(m\) simple positive roots by the sign-change argument in the parent proof. If their average is \(\delta_*\), the constraint is active for \(\delta<\delta_*\) and redundant for \(\delta\ge\delta_*\). Indeed an interior constrained minimum must also minimize the unconstrained functional, and if that optimizer lies outside the half-space, every admissible minimum is on its face. The cutoff is nondecreasing in \(\delta\); before release its moment strictly decreases as the half-space enlarges (move a little toward the unconstrained optimum, using uniqueness). The average-root release for the rate may depend on the tilt; substituting the capacity release for it is not justified.

## Three and five heights

For three heights let \(a\) be the \(\Gamma(2,1)\) median. The capacity polynomial is \(R-\min(\delta,a)\); release occurs at \(\delta=a=1.678346990\ldots\). The cutoff at \(\delta=0\) is \(0.101321184\ldots\), and it levels at \(0.366409657\ldots\). Four heights still have twice that plateau value from the smaller leading amplitude.

For five heights before release, write \(P(R)=(R-l)(R-r)\) with \(l+r=2\delta\). At the capacity minimum its negative interval has exactly half of the \(\Gamma(2,1)\) mass: varying the constant term gives that first-order equation. For \(\delta\le a/2\), \(r=a\) and \(l=2\delta-a\le0\). For \(a/2<\delta<\delta_*\), the two positive endpoints are determined by this half-mass condition and their fixed sum. The capacity optimum is unique: equal signs would force the same positive sign-changing roots, and at a fixed next coefficient these determine any remaining root. At release, both the \(\Gamma(2,1)\) and \(\Gamma(3,1)\) masses between the roots are \(1/2\), which adds the free linear first variation. This gives
\[
 (l,r)=(1.163522867\ldots,3.164794233\ldots),\qquad
 \delta_* = 2.164158550\ldots .
\]
The cutoff rises from \(0.006784882\ldots\) at zero detuning to \(0.057328683\ldots\) at release. The passage at \(\delta=a/2\) brings the other root into the prime interval; it is distinct from release of the positive-weight bound. The six-height cutoff \(0.114657366\ldots\) does not move.

## Replay

The code checks the three- and five-height closed moment expressions at 18 parameter values by direct quadrature, and checks the exact phase perturbation for 27 endpoint jets.


```js

const omega=Math.PI/2;
const F=(j,x)=>{let s=1,t=1;for(let k=1;k<j;k++){t*=x/k;s+=t;}return x<=0?0:1-s*Math.exp(-x);};
function invert(fn,y,lo=0,hi=50){for(let i=0;i<90;i++){const x=(lo+hi)/2;if(fn(x)<y)lo=x;else hi=x;}return (lo+hi)/2;}
const a=invert(x=>F(2,x),.5);
let u0=0,u1=a;
for(let i=0;i<85;i++){
 const u=(u0+u1)/2,w=invert(x=>F(2,x),.5+F(2,u));
 if(F(3,w)-F(3,u)>.5)u1=u;else u0=u;
}
const u=(u0+u1)/2,w=invert(x=>F(2,x),.5+F(2,u)),dStar=(u+w)/2;
function cap(delta,m){
 if(m===1){
  const c=Math.min(a,delta);
  const moments=2-c-4*F(3,c)+2*c*F(2,c), poly=r=>r-c;
  return [moments,poly];
 }
 let l,r,d=Math.min(delta,dStar);
 if(d<=a/2){l=2*d-a;r=a;}
 else {const s=invert(x=>F(2,d+x)-F(2,d-x),.5,0,d);l=d-s;r=d+s;}
 const D3=F(3,r)-F(3,l),D4=F(4,r)-F(4,l);
 return [6-4*d-12*D4+8*d*D3,x=>(x-l)*(x-r)];
}

const out=[];
for(const m of [1,2])for(const d of [-1,0,a/2,.9,1.5,a,2,dStar,3]){
 const [M,P]=cap(d,m);let check=0;
 const h=50/200000;for(let i=0;i<200000;i++){const r=(i+.5)*h;check+=h*r*Math.exp(-r)*Math.abs(P(r));}
 if(Math.abs(check-M)>1e-7)throw Error([m,d,M,check]);
 out.push([m,d,1/(omega**m*M)**2]);
}
// Check the endpoint-coordinate shift on the exact even canceler B^m/2^m.
for(const k of [-3,1,4])for(const x of [.2,1.5,4])for(const m of [1,2,3]){
 const T=1e6,w0=omega+k/T,ph=-w0*(1-x/T);
 const real=T*(1+Math.cos(2*ph))/2,imag=T*Math.sin(2*ph)/2;
 const target=-omega*x+k;
 let u=1,v=0;for(let i=0;i<m;i++)[u,v]=[u*real-v*imag,u*imag+v*real];
 const phase=[1,0,-1,0][m%4], quadr=[0,1,0,-1][m%4];
 if(Math.hypot(u-phase*target**m,v-quadr*target**m)>1e-4*(1+Math.abs(target)**m))throw Error("phase detuning");
}
console.log({gammaMedian:a,fiveHeightsRelease:dStar,roots:[u,w],out});

```
