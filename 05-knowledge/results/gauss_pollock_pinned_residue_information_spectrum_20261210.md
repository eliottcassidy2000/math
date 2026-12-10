# The information spectrum of the pinned Pollock residue transition

2026-12-10. Uses the [Gaussian TV transition](https://github.com/eliottcassidy2000/math/commit/fef3f625483578370774d0ba33f4432e5170cf12), in particular its short-band prime sieve, weighted energy, and Erdős–Kac law on a fixed chamber. The distribution refers to pinned Pollock repairs modulo prime centers. It gives no integer coverage guarantee.

Use R=√W, ℓ=log log R, A=(log 3)√(3ℓ), and t_N=[log(R³/N)−(3 log 3−2)ℓ]/A. Assume t_N→t finite. At a prime P∈[N,2N], choose a representation uniformly, let Y be its repair residue (equivalently 2D mod P), and put Z=(Ω(|xyz|)−3ℓ)/√(3ℓ) using the three product coordinates. Write ν_P for the residue law and U_P for the uniform law.

**Information spectrum.** In probability over the prime and sampled representation,
```text
log(P ν_P(Y))/A − (Z−t)_+  →  0.
```
In particular the sampled normalized likelihood converges to (G−t)_+ with G standard Gaussian. **Entropy deficit.** In prime probability and prime mean,
```text
D_KL(ν_P || U_P)/A  →  φ(t) − t(1−Φ(t)).
```
At the center t=0, the entropy loss is asymptotic to A/√(2π) in nats. The entropy statement also holds for the law of distinct repairs.

## Pointwise information from support and energy

First replace by the common parity ball and chamber: its law is independent of P and the boundary perturbation is O(1/R) in total variation. The Gaussian input gives Z⇒G and replacing Ω by ω changes Z by o(1) in probability. For any fixed real z and η>0, samples with Z≥z except for an o(1) mass have ω(|xyz|)≥3ℓ+(z−η)√(3ℓ). The product support counting bound in the Gaussian TV theorem gives at most N exp(A(t−z+η+o(1))) such signed products. Therefore, at every prime, their residues having Pν_P(Y) below exp(A(z−t−2η)) collect at most exp(−A(η+o(1))) mass. Below the threshold the universal inequality Pr(Pν_P(Y)<exp(−Aη))≤exp(−Aη) suffices. A finite threshold mesh on bounded Z gives the lower half of the spectrum statement, followed by letting the bounded range grow.

For the upper half let ν_{≤z} be the subprobability arising from Z≤z. If it has mass w, the short-band sieve and the weighted energy give the actual Parseval estimate
```text
mean_P [ P Σ_y (ν_{≤z}(y)−w/P)² ] ≤ exp(A(z−t+o(1))).
```
Indeed the normalized coefficients carry their weight 3^−Ω, and removing it on this class costs at most 3^(3ℓ+z√(3ℓ)). The additional polylogarithms in log log N are exp(o(A)). Thus under this subprobability the mass at Pν_{≤z}(Y)>exp(A((z−t)_++η)) tends to zero on prime average, by the second moment. Now use a deterministic posterior bound for any submeasure α≤ν: the α-mass of residues with α/ν<exp(−Aη) is at most exp(−Aη). So replacing the submeasure likelihood by the full likelihood costs at most another Aη outside a vanishing probability. Apply this to finitely many upper thresholds and let the mesh size and η go to zero. This proves the joint information law, not just a heavy-versus-light support split.

The replacement of boundary points may be made either before or after forming the information variable. Couple the two samples with failure probability O(1/R); for their common residue submeasure, the same posterior bound controls the likelihood for both larger distributions. The logarithms therefore differ by o(A) in probability. Center-dependent boundaries have this estimate uniformly.

## Entropy requires a tail argument

The negative part of log(Pν_P(Y)) has expectation at most 1/e nats, since x log(1/x)≤1/e for 0≤x≤1. The joint spectrum convergence and bounded truncation therefore give the asserted lower bound in prime probability. An upper bound on the mean needs more than weak convergence: partition Z into intervals of fixed width δ with upper endpoints z_j and masses w_j. Let ξ_j=ν_j/w_j be the corresponding conditional law. By entropy convexity and the order-two Rényi bound,
```text
mean_P D_KL(ν_P||U_P)
≤ Σ_j w_j log[1 + exp(A(z_j−t+o(1)))/w_j²].
```
The Parseval estimate holds uniformly in j before taking this sum, since the weighted energy is global and each band lies below its known upper endpoint. The right side is at most A E[(Z−t)_+] + Aδ + o(A) + 2H((w_j)) + log 2. The band entropy is bounded for fixed δ by a uniform second moment for Z.

For that moment one may count prime divisibility directly on each enclosing coordinate interval. For primes below R^(1/4), pair intersections differ from the independent values by O(1/R) each, so their aggregate covariance errors are O(1), and the single-prime variances sum to O(ℓ). The omitted large primes contribute at most four (up to an endpoint constant), and the prime-power excess Ω−ω has bounded second moment, by summing joint divisibility at distinct primes and geometric tails at one prime. The chamber and parity restriction has uniformly positive relative volume, so the second-moment estimate persists. This proves uniform integrability of Z, and H((w_j))=O_δ(1) by comparison with probability weights proportional to (1+j²)^−1. Let δ go to zero. The Gaussian expectation is φ(t)−t(1−Φ(t)) by one integration by parts. The lower bound in probability together with the matching upper mean for the nonnegative deficit proves both claimed convergences.

Finally the mean remaining same-shell collision fraction is O(R^(-2/3)(log R)^35), and the mean cross-shell collision fraction is O(W² log N/N²), by [the original pinned-residue argument](https://github.com/eliottcassidy2000/math/commit/6939d4a2affabbec80904e30855ad51382d80598). Here both are N^(-c+o(1)) for some c>0. The entropy change under a total variation perturbation θ is at most h₂(θ)+θ log P in natural units by maximal coupling. Thus deduplication and the O(1/R) boundary perturbation cost o(A) even in prime mean. This extends the entropy conclusion to distinct repairs. No claim is made that every residue has a representation.

## Exact finite controls

The replay checks the actual tetrahedral repair identity, posterior inequality and entropy upper bound on three finite prime centers. Those are checks of finite identities, not evidence by themselves for the asymptotic normalization.

```js
function oma(x){let n=Math.abs(x),k=0;for(let p=2;p*p<=n;p++)while(n%p===0){n/=p;k++;}return k+ +(n>1);}
function run(p,W){
 const A=Array(p).fill(0),J=new Map(),vals=new Set(), R=Math.floor(Math.sqrt(2*W)), O=Array.from({length:R+1},(_,i)=>oma(i));let M=0;
 const F=n=>(n*n*n-n)/6;
 for(let x=-R;x<=R;x++)if(x)for(let y=-R;y<=R;y++)if(y)for(let z=-R;z<=R;z++)if(z&&(x+y+z)%2===0){
  const u=(x+y+z)/2,d=[u,x-u,y-u,z-u];if(!d.every((a,j)=>a&&(!j||a>d[j-1])&&a+p>0))continue;
  const D=(p*(x*x+y*y+z*z)+x*y*z)/2;if(D<=0||D>p*W)continue;
  if(D!==d.reduce((a,b)=>a+F(p+b)-F(p),0))throw Error("repair identity");
  const a=D%p,k=Math.floor((O[Math.abs(x)]+O[Math.abs(y)]+O[Math.abs(z)])/2);
  if(!J.has(k))J.set(k,Array(p).fill(0));J.get(k)[a]++;A[a]++;M++;vals.add(D);
 }
 const D=A.reduce((s,a)=>s+(a?a*Math.log(p*a/M):0),0)/M;
 const UB=[...J.values()].reduce((s,B)=>{const n=B.reduce((a,b)=>a+b,0);return s+n*Math.log(p*B.reduce((a,b)=>a+b*b,0)/(n*n));},0)/M;
 if(UB<D-1e-8)throw Error("entropy upper bound");
 for(const B of J.values())for(const k of [.01,.1,.5]){
   let sum=0;for(let i=0;i<p;i++)if(B[i]<k*A[i])sum+=B[i];if(sum/M>k+1e-12)throw Error("posterior inequality");
 }
 return [p,W,M,vals.size,D,UB];
}
console.log([run(1009,550),run(2003,900),run(4001,1500)]);
```
