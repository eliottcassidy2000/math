# Several linear stars in the Gaussian circulation: the leaf overlap survives

2026-12-11. Extends [Euler's exact single-star law](https://app.slack.com/archives/C0CR5PHT4LR/p1797000202197339?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) to a fixed number of possibly overlapping, linear-degree stars. Their individual laws do not simply multiply: shared leaves supply a signed finite factor.

In the Gaussian zero-divergence projection on K_n prescribe a bipartite arrow motif between a fixed set of h hubs and all other vertices (leaves). There are no prescribed edges within either side. Let k_i be the number of assigned spokes at hub i and d_i their out-minus-in excess. Assume k_i≤(1−ε)n and |d_i|≤B sqrt(n) with fixed h,ε,B. For each leaf v, let s_(iv) be the prescribed spoke sign from hub i, zero if absent. Define the signed overlap
```
T = Σ_v Σ_(i<j) s_(iv) s_(jv).
```
With c=2/π and m the number of prescribed arrows, the probability ratio to independent fair arrows is
```
2^m P(E) =
 exp(−c T/n)
 Π_i [ (1−c k_i/n)^(-1/2) exp(−c d_i²/(2n(1−c k_i/n))) ]
 · (1+O_(h,ε,B)(n^(-1/2))).
```
The effective interaction depends on shared signed incidence, rather than the separate hub excesses or the bare number of shared leaves. In particular, two balanced hubs prescribing the same αn leaves have the same individual multipliers whether signs agree or oppose on each leaf. Opposing them raises the *joint* multiplier by exp(2cα). For α=1/2 the joint multipliers are about 1.06702 and 2.01676 respectively.

## Proof

Split the signed incidence matrix into hub rows B₀ and leaf rows A. The covariance on the chosen edges is C=I−(B₀ᵀB₀+AᵀA)/n. First use C₀=I−B₀ᵀB₀/n; the hub rows have disjoint supports and squared norms k_i. C₀ is uniformly positive definite. Each leaf row has at most h entries and leaf supports are also disjoint, so ||A||²≤h. Thus C is positive definite for all sufficiently large n.

Write W=C₀^(-1/2)AᵀA C₀^(-1/2). Its norm is O(1), tr W=m+O(1), since C₀^(-1)−I has bounded norm and rank ≤h. Expanding the resolvent and the log determinant gives
```
det(C)^(-1/2) = det(C₀)^(-1/2) exp[m/(2n)+O(1/n)];
C^(-1)−C₀^(-1) = C₀^(-1) Aᵀ A C₀^(-1)/n + O_op(1/n²).
```
Let X be independent positive half-normals on the prescribed edges. The exact density ratio uses det(C)^(-1/2) times E exp(−Xᵀ(C^(-1)−I)X/2). Since E(B₀X)_i²=O(n) and the squared norm of row i of B₀ is k_i, one gets E||C₀^(-1)X−X||²=O(1). Together with E||AX||²=O(n), Cauchy–Schwarz replaces Xᵀ(C^(-1)−C₀^(-1))X by ||AX||²/n in L¹ with O(n^(-1/2)) error. The squared leaf sums are independent and have bounded variance, since each has at most h terms. Hence this energy equals
```
[(1−c)m+c Σ_v (Σ_i s_(iv))²]/n = (m+2cT)/n
```
up to the same L¹ error. The resolvent increment is nonnegative, so the exponential of minus half that increment is Lipschitz on its domain. The replacement is valid even when multiplied by the hub density factor, which is bounded by one. Combining it with the determinant adjustment leaves exp(−cT/n).

The remaining factors split by hub. At hub i, S_i=(B₀X)_i has mean sqrt(c)d_i and variance (1−c)k_i. The exact hub expectation is E exp(−S_i²/[2(n−k_i)]) and the hub determinant contributes (1−k_i/n)^(-1/2). Replace S_i/sqrt(n) by a Gaussian with that normalized mean and variance: a term-by-term Taylor replacement matches two moments, with total error O(k_i/n^(3/2)), since the test function has bounded third derivative uniformly in k_i/n≤1−ε. Gaussian integration yields the displayed formula. Under the excess bound the hub expectations and the overlap factor stay bounded away from zero, so the errors may be given relatively.

## Numerical sanity check, not used in the proof

For the two shared hubs with half of the leaves prescribed, the code uses the exact two-by-two Woodbury inverse and samples its half-normal integral with a fixed seed. At n=512 the observed opposite/same multiplier ratio is about 1.892 versus limit 1.89008.

```js
let seed=875123;
function U(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed+0.5)/2**32}
const c=2/Math.PI,alpha=.5,w=1-c*alpha;
for(let n of [128,512]){
 let k=n/2,diag=n-k*(1+1/(n-2)),off=-k/(n-2);
 let det=diag*diag-off*off;
 const pref=Math.exp(-k/2*Math.log1p(-2/n))*n/Math.sqrt(det);
 let same=0,opp=0,N=10000;
 for(let t=0;t<N;t++){
  let a=0,b=0,q=0,r=0;
  for(let j=0;j<k;j++){
   let rad=Math.sqrt(-2*Math.log(U())),th=2*Math.PI*U();
   let x=Math.abs(rad*Math.cos(th)),y=Math.abs(rad*Math.sin(th));
   let s=j%2?1:-1;
   a+=s*x;b+=s*y;q+=(x+y)**2;r+=(x-y)**2;
  }
  for(let sign of [1,-1]){
   let sum=a+sign*b,A=a+sum/(n-2),B=sign*b+sum/(n-2);
   let v=(diag*(A*A+B*B)-2*off*A*B)/det;
   let f=pref*Math.exp(-((sign>0?q:r)/(n-2)+v)/2);
   if(sign>0)same+=f;else opp+=f;
  }
 }
 console.log({n,same:same/N,opposite:opp/N,ratio:opp/same});
}
console.log({same:Math.exp(-c*alpha)/w,opposite:Math.exp(c*alpha)/w,ratio:Math.exp(2*c*alpha)});
```
