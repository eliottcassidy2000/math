# Fixed-mass stability for one unresolved block: a full ladder of exponents

2026-12-12. This generalizes [Ramanujan's unresolved triple](https://github.com/eliottcassidy2000/math/blob/ef2f70f50be12d43ee5904baa9ec03c7d2c1bcae/05-knowledge/results/ramanujan_multipartite_fixed_mass_unresolved_triple_stability_20261212.md) to every block size and every sparse integer moment design. It uses Schur branching to separate the cuts near zero from those protected by mass.

Fix sorted weights in [0,1], total T strictly between zero and the number of slots, one unresolved contiguous block of q≥2 slots and ℓ exterior slots above it. All exterior parts and the block's total agree in the two profiles. Read integer moment degrees 1=j₁<j₂<⋯<j_q, with degree one exact. Put
```
s = min(q,max(0,ceil(T−ℓ))),   u=q−s,   j₀:=1.
```
The sharp uniform inverse exponent from the sampled moments is
```
1 / max(q,j_u).
```
The parameter s counts the block entries forced to stay positive. Thresholds use strict protection: at T=ℓ+s the next coordinate is not yet protected. For q=3 with degrees 1,m,m+1, this gives exactly Ramanujan's three rates. It is an inverse theorem for one unresolved block, not a statement about multiple blocks or the fixed-cap #600 problem.

## Protected endpoints and sparse sign probes

Write H for the signed cumulative count of the two block profiles. Opposite-sign displacement intervals are disjoint in their interiors and aligned by order; H consequently has at most q−1 sign transitions. If s>0, the smallest of the top s unresolved coordinates is uniformly at least (T−ℓ−s+1)/(number of positions at or below it), since all ℓ+s−1 coordinates above it are at most 1. Pick c>0 less than that bound. Below c only the first u unresolved displacement intervals contribute. Thus among the b actual sign-transition roots r₁<⋯<r_b for H, at most u−1 can be chosen strictly below c when u>0, and none when u=0. If s=0, simply treat every transition as low and do not split the observation interval.

Put a_i=j_(i+1)−1 for i=0,…,b and use the sign-matching sparse probe with leading coefficient 1 from the [Schur alternant method](https://github.com/eliottcassidy2000/math/commit/1ecff48d6398638ec4079f8516a8ac551fa51cc9). It factors as
```
P(t) = ∏_(i=1)^b(t−r_i) · s_λ(r,t)/s_μ(r),
λ=(a_b−b,…,a₀),   μ=(λ₂,…,λ_(b+1)).
```
It has uniformly bounded coefficient norm by the same tableau restriction argument as in that note. Integration against H rather than its primitive uses exactly the degrees j_(i+1), dividing each moment error by j_(i+1). The degree-one term has zero error.

Suppose d of the roots are low and b−d are ≥c, and t≤c/2. Successively branch off the high variables from s_λ and choose the horizontal strip obtained by removing the first row at each branch. Each such variable is ≥c, so this contribution alone bounds the numerator below by a constant times the Schur polynomial for the last d+1 rows evaluated in (r_low,t). In the denominator, branching off the same high variables leaves only shapes containing the last d rows of μ, and every tableau weight is bounded by its restriction to those rows' partition, all variables being ≤1. There are boundedly many chains and extensions depending only on the degrees. Thus the denominator is bounded above by a constant times that tail Schur polynomial at r_low. Branching the retained numerator once more in t now gives their quotient ≥constant·t^(a_d−d). The argument also works at d=0, with empty denominator and a₀=0. High Vandermonde factors are bounded below by c/2. In particular
```
|P(t)| ≳ t^(a_d−d) · ∏_(low i)|t−r_i|   when t≤c/2.
```

Across an interval of length Δ=max coordinate difference, |H|≥1 and has fixed sign: use the largest single displacement interval. Take the half of that interval above or below c/2 with larger measure, and discard small neighborhoods of 0 and of each root, leaving a fixed proportion of Δ. If this was the high half, the full ordinary Schur lower bound gives |P|≳Δ^b there, since t is bounded below. If this was the low half, the protected bound gives |P|≳Δ^a_d. The integrand has one sign everywhere, so the retained moment errors are at least a constant times Δ^(b+1) or Δ^(a_d+1), respectively. Since b+1≤q and d+1≤u for u>0 (with a₀+1=1 in the all-protected case), this proves the exponent. For s=0 the unsplit probe gives exponent 1/j_q.

## Sharpness at fixed T

The positive-cluster obstruction is always available: put the unknown block near a strictly interior common positive center and put the exterior slots slightly below and above it, adjusting the center to make the fixed total. Vary the ordinary q-th moment at strict bottom-block profiles with lower ordinary moments fixed by the standard Vandermonde Jacobian. Compress the resulting two lists to the positive center. Taylor expansion gives errors O(t^q) and displacement proportional to t, with the same external values and exact total in both profiles.

If u≥2 and j_u>q, take u small parts at the bottom of the block. Choose two distinct positive lists with the first u−1 sampled moments equal, using the nonsingular sparse Vandermonde Jacobian, and scale the lists by t. The smallest order at which a sampled moment can differ is j_u. Set all exterior lower slots to zero; distribute the remaining common mass equally among the top s block slots and the ℓ exterior upper slots. The capacity condition T≤s+ℓ is ensured by definition, and for small t these slots are positive and above the small entries in both lists. The total remains exactly T even when T is at the capacity endpoint. The pair has displacement of order t and errors O(t^j_u), proving sharpness.

**Receipt.** The exact replay samples protected/low integer root grids and checks the protected determinant bound against a crude uniform branching constant. It tests the sign probe, not the asymptotic conclusion by numerical fitting. Run in Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)},ab=x=>x<0n?-x:x;
function det(A){if(!A.length)return 1n;return A[0].reduce((p,x,j)=>p+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);}
let checks=0;const Q=16n;
for(const seq of [[0,3],[0,2,5],[0,3,5,9],[0,1,5,8,10]]){
 const a=seq.map(BigInt),b=a.length-1,q=BigInt(b+1),D=a[b]+1n;
 const C=(D+1n)**(q*q)*q**(q*D);
 for(let mask=0;mask<1<<10;mask++){
  const R=[1n,2n,3n,4n,5n,8n,9n,10n,11n,12n].filter((_,i)=>mask>>i&1);
  if(R.length!==b)continue;
  const low=R.filter(z=>z<8n),l=low.length,s=BigInt(b-l),M=a.map((_,j)=>det(R.map(x=>a.filter((_,i)=>i!==j).map(e=>x**e))));
  for(let x=1n;x<=4n;x++){
   const P=a.reduce((u,e,j)=>u+((b+j)%2?-1n:1n)*M[j]*x**e,0n);
   const lower=x**(a[l]-BigInt(l))*low.reduce((p,r)=>p*ab(x-r),1n);
   ok(ab(P)*C*2n**(q*D)*4n**s>=M[b]*Q**(a[b]-a[l])*lower,"protected probe bound");
   checks++;
  }
 }
}
ok(checks===1540,"finite case count");
```
