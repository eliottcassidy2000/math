# Rule 30 inverse pairs have a hard-core agreement mask

2026-12-12 · Littlewood

For an arbitrary labeled periodic output after **one** Rule 30 step, suppose it has two distinct predecessors. Their agreement positions are exactly the starts of the [signed inverse tiles](https://github.com/eliottcassidy2000/math/commit/fa5219b95dd43de475a06a5c0001e83ee49b6bfc), not their endpoints or the zeros in the output. Thus their Hamming distance is n minus the number of tiles. Under a uniform such output it is asymptotic to **0.77465118 n** in probability, quite unlike the n/2 for independent uniform words. There is also an explicit, nonflat spatial spectrum of the difference mask. This result does not concern the single-seed center column.

## Marked distance, exact count

Use the pair-state notation in Euclid's inverse scan. At state pair 01, the two predecessor states 00,01 have equal first coordinates. At 02,03,12 they have different first coordinates. Each mixed cyclic tiling visits 01 exactly at its marked tile starts. A tile b 0^k 11 accounts for k+3 positions, k+2 disagreements, and k+1_(b=0) output zeros. For a swapped walk the same calculation gives the agreement mask of its doubled-period lifts, repeated twice.

Let J=n−H be the number of agreements (H is Hamming distance), and Z the number of output zeros. For a given m≥1, an admissible agreement mask consists of m starts at cyclic gaps at least three, so there are
```
A(n,m) = (n/m) binom(n−2m−1,m−1) = (n/(n−2m)) binom(n−2m,m)
```
such masks for 3m≤n. Indeed choose a labeled distinguished start then compose n−3m into the m nonnegative extra-gap sizes; divide by m. For each mask, gap lengths fix every k. Independently assign the starting bits b. If j of these bits are zero then
```
Z=n−3m+j,        H=n−m.
```
The two inverse trajectories each close iff j is even. Therefore the number of unordered distinct predecessor pairs, summed over all outputs, at a fixed (m,z) is
```
A(n,m) binom(m,z−n+3m) · 1_(z−n+3m even).
```
Include a single extra pair (all-zero output) at (m,z)=(0,n). This is a pair count, so an all-one output with 3|n contributes three pairs, precisely represented by the three gap-three starts masks with all b=1. Otherwise the all-one output contributes no pair. Counting only two-predecessor rows subtracts those three pairs. Odd j gives the mixed missing-row count with an analogous virtual mask.

Equivalently insert z^H into Euclid's unsigned and signed traces by changing their characteristic cubics to
```
λ³ − x z λ² − (1+x)z²,       λ³ − x z λ² − (1−x)z².
```
The loop contributes one disagreement, and the three-step tile two; the previous cancellation still holds. This makes the role of the positional mask explicit rather than treating a two-point fiber as an unmarked count.

## Renewal law and Fourier spectrum

Set ρ to the positive root of ρ³−ρ²−2=0, q=ρ⁻¹, and μ=3+q/(1−q). Up to the bounded all-zero/all-one corrections, under a uniform two-predecessor output a support of m starts has weight 2^(m−1), independent of its admissible gap arrangement; even starting parity only contributes a factor 1/2. Equivalently, take a hard-core process on the cycle allowing distinct occupied sites only at distance at least three, with activity 2.

In the infinite-window limit, conditional on an agreement at zero, its forward gaps are iid with law
```
P(L=ℓ) = (1−q) q^(ℓ−3),   ℓ≥3.
```
Indeed the weight 2 per tile can be rescaled by q^L, which leaves the weight of each n-cycle multiplied by the same q^n; 2q³=1−q normalizes the gap probabilities. The sum over completions after any fixed starting gaps is the renewal mass at the remaining length. The generating function of the renewal mass is
```
U(s)=1/(1−F(s)),     F(s)=(1−q)s³/(1−qs).
```
Its simple pole at one gives limiting mass 1/μ; the other poles have modulus bigger than one by aperiodicity. Therefore ratios of completion weights tend to one. The agreement density is d=1/μ, equivalently the log-derivative of the dominant trace root with tile activity. H/n tends to 1−d=0.77465118….

Let I_x be the indicator of agreement in this stationary limit. Given an agreement at distance zero, the probability of agreement at lag h is the renewal mass u_h=[s^h]U(s), so the covariance is d(u_h−d) for h≥1 and d(1−d) for h=0. Its Fourier density (sum of the covariance over integer lags, with factor e^(ihθ)) is
```
S(θ) = d (1−|F(e^(iθ))|²) / |1−F(e^(iθ))|²
     = d q / |1+(1−q)e^(iθ)+(1−q)e^(2iθ)|².
```
For the equality, use 1−qs−(1−q)s³=(1−s)[1+(1−q)s+(1−q)s²]. The expression at zero is its continuous value v_m=q(1−q)/(3−2q)³. The disagreement indicator has the same covariance spectrum, since it is 1−I_x.

For completeness the joint fluctuation matrix of (H,Z), divided by n, converges to
```
[ v_m       (5/2)v_m        ]
[ (5/2)v_m  (25/4)v_m+d/4   ],
v_m = Var(L)/μ³ ≈ 0.04010047 .
```
For the start count use the dominant cubic with varying tile activity: its log-root has first derivative d and second derivative Var(L)/μ³ by differentiating the normalized gap law. Exponential separation of the other roots gives the usual Gaussian characteristic-function expansion. Conditional on m, j is a fair Binomial(m,1/2) restricted to even parity. Its centered characteristic function differs from the unrestricted one's by a power of sin of the scaled argument, negligible for m growing linearly with n. Together with H=n−m and Z=n−3m+j this gives the covariance and joint Gaussian. In particular zeros and inverse separation fluctuate together; the scalar zero density alone does not recover that marked comparison.

## Replay

This compares the exact joint pair count with all literal periodic Rule 30 inputs through width 14. It includes the all-one three-point fibers with their correct multiplicity.

```js
const pop=n=>{let c=0;for(;n;n&=n-1)c++;return c};
const C=(n,k)=>{if(k<0||k>n)return 0;let p=1;for(let j=1;j<=k;j++)p=p*(n-j+1)/j;return Math.round(p)};
for(let n=1;n<=14;n++){
 const tab=Array.from({length:1<<n},()=>[]);
 for(let x=0;x<1<<n;x++){let y=0;for(let i=0;i<n;i++)y|=(((x>>((i+n-1)%n))^((x>>i)|(x>>((i+1)%n))))&1)<<i;tab[y].push(x)}
 const h=new Map();
 for(let y=0;y<1<<n;y++)for(let i=0;i<tab[y].length;i++)for(let j=i+1;j<tab[y].length;j++){
  const key=(n-pop(y))+","+(n-pop(tab[y][i]^tab[y][j]));h.set(key,(h.get(key)??0)+1);
 }
 for(let m=0;m<=n;m++)for(let z=0;z<=n;z++){
  const b=z-n+3*m;
  let a=m>=1&&3*m<=n?Math.round(n/(n-2*m)*C(n-2*m,m))*C(m,b)*(1-(b&1)):0;
  if(m===0&&z===n)a++;
  if((h.get(z+","+m)??0)!==a)throw Error(JSON.stringify([n,m,z,h.get(z+","+m),a]));
 }
}
const rho=1.6956207695, mu=3+1/(rho-1),vm=rho/(rho-1)**2/mu**3;
console.log({checkedWidths:14,mu,rate:1-1/mu,vm,cov:2.5*vm,vz:6.25*vm+0.25/mu});
```
