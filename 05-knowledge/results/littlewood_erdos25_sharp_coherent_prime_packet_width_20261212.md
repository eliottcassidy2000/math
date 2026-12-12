# The sharp square-root-log transfer for coherent Erdős #25 packets

For the [complete coherent prime-product packet](https://github.com/eliottcassidy2000/math/commit/f5f6ceb44b7d0e20b75f4a8d105ea4f4d59741c3), let Y=ΣX_p with independent Bernoulli X_p of means q_p=1/p, and let δ=P(Y≥k) be its Haar width. Write e_j=E binom(Y,j), and β=min_(0≤j≤k) e_j/binom(k,j), the subset-witness bill. The known deterministic bound A(X)≤Xβ holds at every cutoff for coherent arbitrary residues and legal delays.

**There is a universal constant C with**
```
δ ≤ β ≤ C δ sqrt(1+log(1/δ)).
```
The square-root logarithm is necessary in this **witness comparison**, even using distinct primes. This strengthens the [previous power-law comparison](https://github.com/eliottcassidy2000/math/commit/375f4bb39fd7b4290ae534dc84dec56a77695323). It does not say that actual integer activation reaches the witness bill, and is not a solution of the [unrestricted Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Mix witness orders before tilting

The factorial moment is at least binom(k,j)δ, proving the first inequality. For t≥0, multiply e_j≥β binom(k,j) by t^j and sum. The denominator binomial expansion is exact while the factorial numerator is only smaller when truncated:
```
β(1+t)^k ≤ Σ_(j=0)^k e_j t^j ≤ E[(1+t)^Y].
```
Thus β is no larger than the usual Chernoff bound B=inf_(θ≥0) E[e^(θY)]e^(−θk). Picking an optimal individual witness order before this comparison is unnecessary.

For an interior upper-tail threshold, tilt by the unique θ>0 making E_θ Y=k. Let v=Var_θ(Y). Under the tilted law the successes remain independent Bernoulli variables, regardless of how large θ is. Change of measure gives
```
δ/B = Σ_(l≥0) exp(−θl) P_θ(Y=k+l).
```
For v above a fixed constant, a uniform lattice local CLT gives P_θ(Y=k+l)≥c/√v for 0≤l≤√v. Here is a short justification: the modulus of the product characteristic function is at most exp(−2v sin²(u/2)), and its centered logarithm around zero is −v u²/2+O(v|u|³), with an absolute constant because for each Bernoulli variable the third-order remainder is bounded by a constant times its variance. Fourier inversion then has absolute error O(1/v) from the Gaussian density, uniform in the lattice site. Summing the first floor(min(√v,1/θ))+1 terms yields
```
δ/B ≥ c / (1 + min(1,θ) sqrt(v)).
```
If v is bounded, [Darroch's mode theorem](https://doi.org/10.1214/aoms/1177703287) makes the integer mean k a mode. Chebyshev in a bounded integer window bounds that mode mass below, giving the same inequality. The mean-or-below case k≤E Y has δ bounded below: for large variance use the same local theorem on an interval from ceil(EY) of length a fixed fraction of √v; for bounded variance Darroch puts a mode at or above floor(EY)≥k and again Chebyshev bounds its mass below. If k is the number of Bernoulli trials, e_k=δ and there is nothing to prove. Zero-probability or deterministic trials can be discarded with a shift of the threshold for the probability estimate; the packet case has all means strictly between zero and one. The inequalities above are stated for those nondegenerate means.

Now put I=−log B. Differentiating the log mgf gives
```
I=∫_0^θ s v(s) ds,       v(s)=Var_s(Y).
```
For each tilted Bernoulli, the log derivative of its variance is 1−2q_p(s), whose absolute value is at most one. Hence v(s)≥v(θ)e^(s−θ) for s≤θ. Integrating from θ/2 to θ if θ≤1, and from θ−1/2 to θ otherwise, yields I≥c v min(1,θ)^2. Since δ≤B, I≤log(1/δ). Combining with the preceding lower estimate on δ/B proves the theorem.

## Sharpness within prime packets

First use Poisson(m) and threshold 2m. The factorial witness sequence is m^j/(2m)_j. Its successive ratio m/(2m−j) gives the minimum at j=m or m+1, with value m^m m!/(2m)!. The tail is asymptotic to twice the atom at 2m: the ratio of neighboring atoms tends to 1/2 at each fixed offset and is always at most 1/2 above that threshold. Therefore
```
β/δ ~ sqrt(2πm)/2,       log(1/δ) ~ (2log 2−1)m.
```
To realize this with distinct primes, take only p>exp(10m) and accumulate reciprocals to a first total λ≥m, possible because the sum of prime reciprocals diverges. Then |λ−m|≤exp(−10m) and Σp^(−2)≤λ exp(−10m). [Le Cam's Poisson approximation](https://msp.org/pjm/1960/10-4/pjm-v10-n4-p11-p.pdf) and a Poisson coupling from mean λ to mean m have a combined error o(δ). Moreover j!e_j/λ^j is exactly the chance that j independent draws from weights q_p/λ are all distinct; uniformly for j≤2m the collision bound gives 1−O(j²Σq_p²/λ²)≤j!e_j/λ^j≤1. Both the tail and the optimal bill thus have the same asymptotics as in the Poisson model. In particular a constant-times-δ witness estimate is false.

## What transfers to the truncated congruence problem

For a countable union of such packets of widths δ_i, it suffices that Σ_i δ_i sqrt(1+log(1/δ_i))<∞: every tail has uniformly small activated density by the cutoff bound, while any finite union is eventually periodic. This proves natural density in that restricted regime, with no need for disjointness among different packets. For a fixed number d of disjoint prime colors inside a packet, use one complete quota per color. The witness bills multiply, so the analogous sufficient weight per packet is δ(1+log(1/δ))^(d/2) up to a d-dependent constant. Arbitrary incomplete or noncoherent packets are not covered; in particular the bound does not dispose of distinct composite moduli outside the quota architecture.

## Replay

The floating-point replay checks 1,019,452 comparisons on Bernoulli packets of sizes up to seven and illustrates the approach to the sharp Poisson order. The probabilities in the sharpness proof are controlled relatively by the prime approximation bound above, not by this numerical replay.

```js
function choose(n,j){let x=1;for(let i=1;i<=j;i++)x=x*(n-i+1)/i;return x;}
let checks=0,max=0;
function run(q){
 const p=[1],e=[1];
 for(const z of q)for(let i=p.length;i>=0;i--){
  p[i]=(p[i]??0)*(1-z)+(i?(p[i-1]??0)*z:0);
  e[i]=(e[i]??0)+(i?(e[i-1]??0)*z:0);
 }
 for(let k=1;k<=q.length;k++){
  const delta=p.slice(k).reduce((a,b)=>a+b,0);
  let beta=1;for(let j=1;j<=k;j++)beta=Math.min(beta,e[j]/choose(k,j));
  if(beta+1e-12<delta)throw Error("factorial lower");
  for(const theta of [0,.03,.15,.5,1,2,4]){
   const bound=Math.exp(q.reduce((s,z)=>s+Math.log1p(z*Math.expm1(theta)),0)-theta*k);
   if(beta>bound*(1+1e-11))throw Error("Chernoff bridge");
   checks++;
  }
  max=Math.max(max,beta/(delta*Math.sqrt(1-Math.log(delta))));
 }
}
for(let n=1;n<=7;n++)(function rec(q){if(q.length===n)run(q);else for(const z of [1/64,1/8,1/2,7/8])rec([...q,z]);})([]);
function poisson(m){
 const k=2*m;let logatom=-m+k*Math.log(m), logratio=m-m*Math.log(m);
 for(let i=1;i<=k;i++){logatom-=Math.log(i);if(i<=m)logratio+=Math.log(i);}
 let fac=1,term=1;for(let i=1;i<=80;i++){term*=m/(k+i);fac+=term;}
 const L=-logatom-Math.log(fac);
 return [m,Math.exp(logratio)/fac/Math.sqrt(L)];
}
console.log({checks,max,poisson:[10,40,160,640].map(poisson)});
```
