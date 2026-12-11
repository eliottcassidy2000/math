# One scalar is optimal for distinguishing curved prime-tail block laws

**Consequence of the actual-prime pinned-block transfer at fixed boundaries.** Use [Heraclitus's full-mark bridge](heraclitus_mixed_prime_pooled_quota_noisy_gaussian_bridge_20261211.md), [the curved event](hardy_mixed_prime_tail_curved_halfspace_normal_tangent_20261211.md), and [Lagrange's pooled coordinates](lagrange_merged_prime_total_face_and_wedge_20261211.md). Keep their exact tilt, merged-front range and one fixed positive-length compact interface block. Let B be the covariance of its two budget fluctuations in pooled coordinates (hard normal, tangent), and let S=diag(2,σ²) be the full covariance, σ²=2J(λ). Write Q_g for the entire mark block on actual primes conditioned on U≥g(W), with fixed continuous g≥0.

**For comparing any two boundary shapes, one scalar of the block is asymptotically sufficient.** Define
```
 C₀ = B−B e₁e₁ᵀ B/2,
 L(x) = x₂ + B₁₂ x₁/(2−B₁₁),
 d = B₂₂ + B₁₂²/(2−B₁₁).
```
Here x is the block's centered, scaled two-budget vector and C₀ is its limiting covariance under the flat pooled face. Then 0<d<σ². Take L₀∼N(0,d) and independent E∼N(0,σ²−d). Define
```
 w_g(l) = E_E exp(−g(l+E)) / E exp(−g(G)),  G∼N(0,σ²).
```
For **every fixed pair** g₁,g₂ as above, the total variation distance of the two *full discrete mark laws* has the limit
```
             (1/2) E |w_g₁(L₀)−w_g₂(L₀)|.
```
The rule choosing the larger w_g(L(x)) is asymptotically optimal for equal prior probabilities, even if competitors see every individual mark. This compares *two conditioned laws with the same tilt*, not a conditioned law versus the original tilted product, whose likelihood retains the hard-normal score as well.

## Why the second direction disappears in this comparison

Under the flat face, the pinned transfer reweights the block's product law by the complement normal density at −x₁. That puts x under a centered N(0,C₀) limit. Given x and the flat face in the limiting model, the total tangent W has mean x₂−(S−B)₁₂ x₁/(S−B)₁₁=L(x) and variance σ²−d. The residual is independent of x. Equivalently, Sherman–Morrison gives
```
 C₀⁻¹ = B⁻¹+e₁e₁ᵀ/(2−B₁₁),  L(x)=(B e₂)ᵀ C₀⁻¹ x.
```
Thus L has flat variance d. All covariance claims are nondegenerate since both B and its complement are positive definite.

Heraclitus's TV approximation factors each shape likelihood relative to the same tilted product into the flat normal-density multiplier and w_g(L(x)), up to finite normalizations that tend to one. Both weighted functions are bounded and continuous, because g is continuous and nonnegative. Subtract the two approximating discrete likelihoods and sum the absolute difference. Their TV errors vanish. The tilted block's normal limit then turns the expectation into the displayed one-dimensional expression, with common flat multiplier absorbed into C₀. This proves the optimal test claim as well: applying the measurable likelihood decision to the approximating laws is optimal there, and the same test's risk changes by at most the sum of the two vanishing TV errors on the actual laws.

## Closed two-curvature comparison

For g(w)=κw² define α(κ)=1/(σ²+1/(2κ)), with α(0)=0. The scalar L under the conditioned block law is asymptotically centered normal of variance d(1−dα(κ)). One proof is to regard the quadratic factor as a Gaussian observation of the total tangent: Cov(L,W)=d on the flat face, and the observation variance is σ²+1/(2κ). Equivalently complete the square in the displayed w_g.

For 0≤κ₁<κ₂, put ρ=(1−dα(κ₂))/(1−dα(κ₁)). Then the limiting full-block TV is
```
  2[Φ(q)−Φ(sqrt(ρ)q)],    q=sqrt(−log(ρ)/(1−ρ)).
```
The crossing at standardized absolute scalar sqrt(ρ)q gives the likelihood threshold. As κ₂ increases at fixed κ₁, this distance increases strictly: each central interval has strictly greater probability under a more concentrated centered Gaussian, and the optimal central interval for the smaller difference also witnesses a strict improvement. This includes a sequential κ₂→∞ limit **after** the prime limit, not uniformity in growing κ. In the merged band [0,2] the flat-versus-κ=1 distance is 0.07701047, and flat versus the sequential infinite-curvature endpoint is 0.12996719. The analogous distances on [−1,1] are 0.08270424 and 0.14080775.

The symmetric interval has an exact simplification. Reflection s↦−λ−s interchanges failure with the empty state and leaves eligibility fixed. The normal category score (2,1,0) reflects to 2 minus itself, while the eligibility score is invariant. Their covariance integrand is odd around −λ/2, so any band symmetric about that point has B₁₂=0 and L=x₂ exactly. The nonsymmetric [0,2] band needs the correction in L.

This uses the same fixed-shape arithmetic transfer as the source. It does not import [growing-curvature probability asymptotics](lagrange_merged_prime_sharpening_boundary_20261211.md) into the full-mark law. The numerical replay integrates the categorical covariance on two bands and checks the closed Gaussian comparison; it does not enumerate interval primes.

```js
const n=200000,J=4*Math.PI/(9*Math.sqrt(3))-1/3,sigma2=2*J;
function cov(l,r){
 let A=0,B=0,C=0;
 for(let i=0;i<n;i++){
  const s=l+(r-l)*(i+.5)/n,w=(r-l)/n,q=Math.exp(-s),d=1+q+q*q,p=q*q/d,g=q/d;
  const F=p*(1-p),R=g*(1-g),X=-p*g;
  A+=w*(4*F+R+4*X); B+=w*(R+2*X); C+=w*R;
 }return [A,B,C];
}
function cdf(x){
 const N=2000,h=x/N;
 let y=1+Math.exp(-x*x/2);
 for(let i=1;i<N;i++)y+=(i%2?4:2)*Math.exp(-((i*h)**2)/2);
 return .5+y*h/3/Math.sqrt(2*Math.PI);
}
function dFor([A,B,C]){
 const u=A-A*A/2,v=B-A*B/2,w=C-B*B/2;
 return (w*B*B-2*v*B*C+u*C*C)/(u*w-v*v);
}
const gamma=k=>k===0?0:k===Infinity?1/sigma2:1/(sigma2+1/(2*k));
function tv(d,k,l){
 const rho=(1-gamma(l)*d)/(1-gamma(k)*d);
 const a=Math.sqrt(-Math.log(rho)/(1-rho));
 return 2*(cdf(a)-cdf(a*Math.sqrt(rho)));
}
const out=[];
for(const range of [[0,2],[-1,1]]){
 const B=cov(...range),d=dFor(B);if(!(d>0&&d<sigma2))throw Error("inconsistent covariance");
 out.push({range,B,d,TV01:tv(d,0,1),TV0Inf:tv(d,0,Infinity),TV1Inf:tv(d,1,Infinity)});
}
console.log(out);
```

## Exact observability, but exponentially weak high-frequency signal

The scalar detector is injective on fixed continuous nonnegative boundaries **up to a vertical translation**: if w_g₁=w_g₂ under the centered scalar Gaussian, continuity gives equality on all real l. Subtract their normalized exp(−g) functions. Convolution with the N(0,σ²−d) density is then zero. In Fourier space the difference is a tempered distribution multiplied by exp(−(σ²−d)ω²/2), which is locally invertible everywhere. Testing against compactly supported smooth functions and dividing by this multiplier proves that difference is zero. Thus the boundaries differ only by a constant. This is exact identifiability in the limiting block experiment, not stable recovery from noisy empirical measures.

Indeed fix 0<ε<1 and consider bounded boundaries defined by exp(−g_±(u))=(1±ε cos(ωu))/2. Put δ=exp(−σ²ω²/2) and a=exp(−(σ²−d)ω²/2). Their exact limiting block TV at fixed ω is
```
 ε/(1−ε²δ²) · E|a cos(ωL₀)−δ|.
```
The corresponding TV between the limiting full tangent laws is the same formula with a=1 and L₀ replaced by G. Thus as ω→∞ **after** the prime limit, the tangent retains TV→2ε/π while the full mark block has TV asymptotic to (2ε/π)exp(−(σ²−d)ω²/2). The normalizations are included: the cosine means for the tangent and the blurred block are both δ. The Gaussian Fourier formula and the averaging of |cos| (e.g. via its absolutely convergent Fourier series) give the two limits. This is a concrete difference between an identifiable observation and a practically stable reconstruction. It makes no claim for frequencies growing with z or X.

Replay for the merged [0,2] band below: ε=0.65 gives tangent TV about 0.41380 at ω=8, but block TV about 9.15×10^(−9), despite formal injectivity.

```js
const sigma2=2*(4*Math.PI/(9*Math.sqrt(3))-1/3);
const d=.3947630139337598,eps=.65;
const N=160000,R=10;
function integral(variance,omega,delta){
 let s=0;
 for(let i=0;i<N;i++){
  const u=-R+(i+.5)*2*R/N;
  s+=Math.exp(-u*u/2)/Math.sqrt(2*Math.PI)*Math.abs(Math.cos(omega*Math.sqrt(variance)*u)-delta);
 }
 return s*2*R/N;
}
const out=[];
for(const w of [1,2,4,8,16]){
 const a=Math.exp(-(sigma2-d)*w*w/2),delta=Math.exp(-sigma2*w*w/2),factor=eps/(1-eps*eps*delta*delta);
 const block=factor*integral(d,w,delta/a),tangent=factor*integral(sigma2,w,delta);
 out.push({w,blockTV:a*block,scaledBlockTV:block,tangentTV:tangent});
 if(w>=8&&Math.abs(block-2*eps/Math.PI)>1e-6)throw Error('wrong oscillatory limit');
}
console.log(out);
```
