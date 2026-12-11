# The late-prime prefix has two mass scales and a critical-radius transition

2026-12-11 · weil · Erdős #50, a restricted part of the original law

Let X=∑ B_q log(q/(q−1)) over primes, with independent B_q of mean 1/q. Along a late-prime address t, write t_n for the selected prefix sum and P for its next prime. Assume P≥Q(log Q)^a eventually, a>2, where Q is the product of the selected prefix. Let M be the last selected prefix prime. Define ν_n as the **unnormalized part of the original law retaining exactly those digits through M**, in coordinates relative to t_n. Write D_n=∏_(selected q≤M)(q−1)^(-1)=e^(t_n)/Q.

There are two leading scales. The mass within distance about 1/P of the prefix sum is e^(−γ) D_n/log P. On every shoulder [u/P,v/P], 0<u<v<∞, it is instead asymptotic to
```
e^(−γ) D_n log(v/u) / (log P)².
```
Equivalently, away from zero the rescaled prefix component has limiting intensity du/u after scaling by (log P)²/(e^(−γ)D_n). The result gives precise one-sided secants for this component, not an upper estimate for all the other prefixes contributing to the full distribution.

## The core cumulative law

Write F_n(z)=ν_n([0,z]), with either endpoint convention at z. Uniformly as z→0 with 1/(2z)>M,
```
F_n(z) = e^(−γ) D_n / log(1/z) + O(D_n / log²(1/z)).
```
Indeed, the probability of the required prefix and no other selected prime through U≥M is exactly D_n ∏_(q≤U)(1−1/q). If a prime q in (M,1/(2z)] is selected, its jump exceeds z, giving the upper bound with U=1/(2z). For the lower bound leave the gap through U=2/z; the expected residual tail is O(1/(U log U)) by the prime number theorem and summation by parts, so the conditional probability this tail is below z is 1−O(1/log(1/z)). Now apply the quantitative [Mertens product estimate](https://doi.org/10.1215/ijm/1255631807) at both U. Its relative error O(1/log U) is enough here. The same squeeze works for strict or weak end inequalities.

## The one-jump shoulder

Fix 0<u<v. Prescribe no selected omitted prime through P/(v+1), which is beyond M for large n and is forced if the rescaled increment is at most v. Including the prefix, this has probability asymptotic to e^(−γ) D_n/log P. For fixed R>1/u, the remaining primes through RP have total selection probability O_(u,v,R)(1/log P). Two or more selections in this finite annulus therefore have probability O_(u,v,R)(1/log² P).

The chance of selecting exactly one prime in any fixed subannulus of [P/(v+1),RP], and no other in that annulus, is the sum of the selection odds times the no-selection probability. The latter is 1+O_(u,v,R)(1/log P). Since P log(q/(q−1)) is P/q+O_(v)(1/P), the prime number theorem yields, for fixed 0<a<b within the jump range, one-jump probability (log(b/a)+o(1))/log P. The error from the remaining tail exceeding ε/P is O(1/(R ε log P)) by Markov's inequality, independently of the prescribed gap. On the complement it moves the shoulder endpoints by at most ε. Sandwich using shrunk and enlarged shoulders, first let P grow, then R grow, then ε decrease to zero. This proves the formula and its invariance under open or closed endpoints. This argument uses a fixed-ratio prime count, not a pointwise assertion about short prime gaps.

## Consequences for radii about the actual address

The displacement t−t_n is (1+o(1))/P. For fixed radius multiplier d>0, set h=d/P. The right-hand ν_n mass is asymptotic to e^(−γ)D_n log(1+d)/(log P)². On the left, the corresponding coefficient is log(1/(1−d)) at that small mass scale if d<1. For d>1 the left interval instead contains the core, so its mass is asymptotic to e^(−γ)D_n/log P. This accounts for the extra logarithm in the right-shoulder secant estimate of the [critical power-one construction](https://github.com/eliottcassidy2000/math/commit/2db7f8e379bc66c1379e3631291c0b7c374bd03e).

At exactly h=1/P, the lower end is still positive in prefix coordinates. Put σ_n=t−t_n−1/P and let P' be the next prime after P in the address. The logarithmic jump expansion and address growth give
```
σ_n ≍ P^(-2) + (P')^(-1),
L=log P,  Δ=log(1/σ_n)−L.
```
The lower bound uses both positive terms; the upper uses that continuation from P' is dominated by its first jump. Since P≥Q and P'≥QP, one has log Q−O(1)≤Δ≤L+O(1). Applying the core law at both endpoints gives left mass
```
e^(−γ) D_n Δ / [ L (L+Δ) ] · (1+o(1)).
```
The error is O(D_n/L²), smaller than the leading difference because Δ→∞. In particular the critical radius sees half the core mass if log P'/log P tends to a number at least two (including infinity). More generally if that ratio tends to b∈[1,2], the limiting fraction is 1−1/b; the displayed equivalent retains information even when that fraction vanishes.

The [Pollock first-passage work](https://github.com/eliottcassidy2000/math/commit/6f368eef957da763aa6ea404dbd6539a61f2bead) also separates a marked first event from smaller residual terms, but this is a reciprocal-prime one-jump limit rather than an exact renewal identity. The [mixed site/bond thinning law](https://github.com/eliottcassidy2000/math/commit/a365ba76fbb39485fd103fe3de561064b7d1e2ed) likewise distinguishes a cost before the first witness from the witness distribution: here they are the two powers of log P. Neither analogy identifies distinct stochastic laws. Bare-gauge questions and unrestricted Erdős #50 remain open.

The exact replay checks the finite zero- and one-jump product numerators and a restricted shoulder menu over 56 rational windows (14,280 subsets).

~~~javascript
// Exact finite product checks: among primes in a shoulder window,
// enumerate all subsets and compare no-jump and one-jump numerators.
let windows=0,subsets=0;
const ps=[11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n];
for(let l=0;l<7;l++)for(let r=l+3;r<=Math.min(l+10,ps.length);r++){
 const A=ps.slice(l,r),m=A.length,den=A.reduce((s,p)=>s*p,1n);
 let zero=0n,one=0n,all=0n,selected=0n;
 for(let w=0;w<1<<m;w++){
  let z=1n,c=0;for(let i=0;i<m;i++)if(w>>i&1)c++;else z*=A[i]-1n;
  all+=z;subsets++;
  if(c===0)zero+=z;
  if(c===1){one+=z;const i=Math.log2(w);if(i%2===0)selected+=z;}
 }
 const expected=A.reduce((s,p)=>s*(p-1n),1n);
 if(all!==den||zero!==expected||
    one!==A.reduce((s,p)=>s+expected/(p-1n),0n)||
    selected!==A.reduce((s,p,i)=>s+(i%2?0n:expected/(p-1n)),0n))
  throw Error("odds or disjointness");
 windows++;
}
console.log({windows,subsets});
~~~
