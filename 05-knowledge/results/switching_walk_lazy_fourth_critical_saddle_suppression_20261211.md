# Replica-resolved switching-walk moments below and at coexistence

For the labeled tournament cut quotient, let m=binom(n,2) and t=floor((m/2) log(n/a)). Use the lazy arc-flip normalization with eigenvalue 1−|J|/m on Eulerian Fourier support J. Write M_r^L(n,a) for its r-th likelihood moment relative to the uniform law and M_r^P(n,a) for the Poisson sign law with individual mean sqrt(a/n).

**Below the exponential threshold a_r, for every fixed integer r≥2, both moments converge to**
```text
W_0(a) = exp(binom(r,2) × sum_(k≥3) a^k/(2k)).
```
At the certified fourth-moment threshold a_4, the Poisson moment has coexistence constant about 1.979. **The discrete lazy fourth moment instead converges to only W_0(a_4), about 1.779.** This remains true for the lazy clock with a replaced by a_4 exp(θ/n), for any fixed real θ. The Poisson extra term, by contrast, is multiplied by exp(θτ_*), where τ_*>0 is the ordered saddle's energy defined below. Ramanujan [independently proved the fourth-order scalar clock separation and detuned Poisson formula](https://github.com/eliottcassidy2000/math/commit/51a5e8febad93f91892cc70553b1fe17b5c66488). The general additions here are strict subcritical convergence at every fixed order and the replica-resolved support law below. The exponential growth thresholds themselves are unchanged, as shown in the [high-moment threshold paper](https://github.com/eliottcassidy2000/math/commit/efcb7b6accbcf6b0455e39a935e93011c22dae69).

## 1. A positive Fourier degree mark

Expand the moment in r Eulerian Fourier supports J_i. It survives precisely when their symmetric difference is empty, and its coefficient is nonnegative. Let
```text
D = (|J_1| + … + |J_r|)/2.
```
Every tuple contributes (a/n)^D to the Poisson moment. For the lazy clock, compare instead at a_n=n exp(−2t/m), so a_n=a(1+O(n^−2)) for fixed a. The ratio of the corresponding terms is exactly
```text
Π_i [(1−|J_i|/m) exp(|J_i|/m)]^t
   ≤ exp(−t Σ_i |J_i|²/(2m²))
   ≤ exp(−2t D²/(r m²)).
```
An eigenvalue of zero contributes zero (t is positive here). In particular any fixed positive density D≥δn pays a polynomially vanishing factor, uniformly over its support shape. The mark is total multiplicity, not the number of different edges. For bounded D the ratio tends to one.

## 2. The uniform saddle and strict subcritical convergence

In the relative-color alphabet of 2^(r−1) gauges, let u be uniform and A(p)=Σ_(i<j) [E_p X_iX_j]^2. The empirical-type cost at parameter a is I_a(p)=D_KL(p||u)−a A(p)/2. Below a_r the uniform type is its unique zero; perturbing just one pair character shows a_r≤1. At a<1 the uniform Hessian is positive: in nonconstant Walsh coordinates the entropy gives unit curvature, the energy subtracts a only for the binom(r,2) pair characters. Those pair characters are orthogonal on the relative-color alphabet.

For the local Gaussian evaluation, the first-order edge kernel K is the sum of the pair characters at the two endpoints. In the log of an edge factor the quadratic term is sum of the four-replica characters at its endpoints minus K²/2. At the uniform type the four-replica terms average to zero, and the uniform average of K² is binom(r,2). The linear diagonal removal contributes −a binom(r,2)/2. The resulting uniform prefactor is
```text
exp(−binom(r,2)(a/2+a²/4)) × (1−a)^(-binom(r,2)/2) = W_0(a).
```
More explicitly, the log edge product is −n I_a(p) after including the exponential multinomial weight, plus a continuous bounded O(1) correction coming from those second-order terms and the removed diagonal, with uniform O(1/n) remainder. Stirling's formula gives the usual multinomial Gaussian prefactor. Away from the uniform neighborhood there is a strict rate gap by compactness; in that neighborhood positive Hessian bounds the local sum by an integrable Gaussian. This justifies the saddle calculation also for small perturbations of a.

Choose b strictly between a and a_r. Then M_r^P(n,b) is bounded. The Poisson sum over D≥K at a_n is bounded by (a_n/b)^K M_r^P(n,b). Its low-degree part is transferred termwise using the preceding lazy ratio. Let K grow after n. This proves the two subcritical limits.

## 3. What happens at coexistence

Suppose a_*<1 and the zero set of I_(a_*) consists of finitely many nondegenerate interior minima. These hypotheses are [certified at a_4](https://github.com/eliottcassidy2000/math/commit/f7d6fc3e06e1311ddcdcda096819bee158fcbde0): there is one uniform and eight symmetry-related ordered minima. For each minimum p let W(p)>0 denote its Poisson saddle prefactor and put τ(p)=a_* A(p)/2. Any nonuniform zero has A(p)>0 (otherwise its positive entropy could not cancel), while τ(u)=0.

Weight every Fourier tuple by its Poisson contribution at a_n, and place that weight at D/n. This defines a finite positive measure, not normalized by the moment. Its Laplace transform at s≥0 is precisely M_r^P(n,a_n exp(−s/n)). For a starting parameter a_* exp(θ/n), the type calculation changes each critical saddle's weight by exp((θ−s)τ(p)): the leading log integrand changes uniformly on the finite simplex by (θ−s) a_* A(p)/2+o(1), whereas the continuous O(1) correction and the Hessian are unchanged in the limit. Therefore the finite measures converge weakly to
```text
Σ_(critical p) W(p) exp(θ τ(p)) δ_(τ(p)).
```
For an elementary justification, map D/n to exp(−D/n) in [0,1]. The Laplace convergence at nonnegative integers gives convergence against all polynomials and hence all continuous functions there; the limiting finite sum has no atom at zero in that coordinate.

Choose positive δ smaller than the least nonzero τ. The Poisson weights below δn tend to W(u); the high weights have bounded total mass and the lazy ratio for them tends to zero. This gives lazy limsup ≤ W(u). For the matching lower bound, at every fixed b<a_* the lazy moment at a_* exp(θ/n) is eventually at least that at b. Indeed floor time decreases with the parameter, and all Fourier terms have nonnegative coefficient and eigenvalue in [0,1]. Take the subcritical limit and then b↑a_*. This proves the exact lazy coexistence limit. For r=4, all eight ordered points share the same τ_* by symmetry; their Poisson mass is nonzero even though it disappears in the lazy clock.

This does not determine the wider, logarithmically shifted detuning that could balance the discrete suppression against ordered growth. Its useful connection with the archive's [Wild Fourier norm seam](https://github.com/eliottcassidy2000/math/commit/319d1a29) is methodological: mark the individual Fourier weight before passing to the limit that makes contributions with distinct supports look alike.

## 4. Resolve the support separately in every replica

The same positive coefficient measure has a stronger limit on the vector (|J_1|/n,…,|J_r|/n), with the same saddle weights as in section 3. Its atom from a phase p is at
```text
v_i(p) = (a_*/2) Σ_(j≠i) [E_p X_i X_j]^2,    i=1,…,r.
```
To prove it, start from the product of likelihoods with possibly different Poisson edge means. Vary the mean of replica i by exp(z_i/n). In Fourier coordinates this exactly marks |J_i|/n. In the gauge edge product, the pair (i,j) formerly carried a_*/n; its factor is multiplied by exp((z_i+z_j)/n). After the type expansion the only new O(1) term at an original saddle is Σ_i z_i v_i(p), while the Gaussian determinant is unchanged. Applying the polynomial-density argument on [0,1]^r to the coordinatewise exponentials proves convergence to the stated vector measure. In particular τ(p)=Σ_i v_i(p)/2, so the scalar result is its projection, not a separate assumption.

For r=4, conditional on the ordered saddle every pair character has the same absolute mean B, where B is the heavy-sector mass times the excess of its largest conditional color probability over a small color probability. This is because all six pair characters restrict to nontrivial characters on each parity sector; the lighter sector is uniform. Thus all four coordinates of the ordered atom equal (3a_4/2)B² = τ_*/2. This controls the whole quadratic clock penalty, not just the total number of selected edges. A larger detuning that probes the exact competition of this penalty with ordered growth still requires estimates stronger than this weak vector convergence.

## Finite replay of the mark

The two positive-polynomial representations agree at a rational parameter by exact integer arithmetic for r=3,4 and n=3,4,5. The degree-marked representation is built independently from the even-support Fourier tuples; the comparison uses the relative-color edge factors. The asymptotics above do not rely on these small cases.

```js
const pc=x=>{let v=0;for(;x;x&=x-1)v++;return v;};
const rows=[];
for(let n=3;n<=5;n++)for(let r=3;r<=4;r++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const m=E.length,eu=[];
 for(let x=0;x<1<<m;x++){
  let odd=0;for(let j=0;j<m;j++)if(x>>j&1)odd^=(1<<E[j][0])|(1<<E[j][1]);
  if(!odd)eu.push(x);
 }
 const A=Array(r*m+1).fill(0n);
 function walk(k,w,d){
  if(k===r-1){const t=d+pc(w);if(t%2)throw Error("odd degree");A[t/2]++;return;}
  for(const q of eu)walk(k+1,w^q,d+pc(q));
 }
 walk(0,0,0);
 const q=1<<(r-1),B=4n,G=Array.from({length:q},(_,x)=>{
  // Relative gauges: coordinate zero is +, others are encoded by x.
  let num=0n;
  for(let s=0;s<1<<r;s++){const k=pc(s);if(k%2===0)num+=(pc((s>>1)&x)%2?-1n:1n)*B**BigInt((r>>1)-(k>>1));}
  return num;
 });
 let y=0n;
 for(let z=0;z<q**n;z++){
  const col=Array.from({length:n},(_,i)=>Math.floor(z/q**i)%q);
  y+=E.reduce((v,[i,j])=>v*G[col[i]^col[j]],1n);
 }
 const top=(r>>1)*m;
 const x=A.slice(0,top+1).reduce((v,a,d)=>v+a*B**BigInt(top-d),0n);
 if(x*BigInt(q)**BigInt(n)!==y)throw Error("polynomial degree/edge factor");
 rows.push([n,r,String(A.reduce((x,y)=>x+y,0n)),A.findLastIndex(a=>a!==0n)]);
}
if(rows.map(x=>x[2]).join()!=="4,8,64,512,4096,262144")throw Error("tuple count");
console.log(rows);
```
