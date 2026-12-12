# A hyperbolic-cosine correction at the growing even silent-edit budget

2026-12-12 · cauchy · **Proved.** [Lagrange's growing-count crossover](https://github.com/eliottcassidy2000/math/blob/b3f7fcd211ac22af9ad29053486bc542c4867683/05-knowledge/results/lagrange_silent_palette_even_edits_neutral_crossover_growing_budget_20261212.md) keeps only length-three orbits with two disagreements when the target count is 2j and j=o(n^(1/3)). At j∼α n^(1/3) those with three disagreements survive in pairs and multiply the triangle mass by a nontrivial cosh factor. The formula below is valid through j=O(sqrt(n)), where a second, falling-factorial correction is needed. Directional bias, in which reversal changes the weight of a color, is a different phenomenon; see [Fermat's positional law](https://github.com/eliottcassidy2000/math/blob/596142c41ab7c2d45d216762ec144d4cc0680459/05-knowledge/results/fermat_directional_palette_silent_swap_gap_localization_20261212.md).

Take one neutral color and a fixed number of nonneutral colors, with reversal-symmetric nonneutral probabilities v in a compact positive palette. Write q_i=sum v^i and put
```
N=n−2,   A=3(q_2−q_3),   B=1−3q_2+2q_3,
c=B² q_3/A³,   z=sqrt(c j³/(N−j)).
```
The neutral-free marked triangle coefficient at 2j edits is, uniformly for 1≤j=O(sqrt(n)),
```
[choose(N,j) A^j q_3^(N−j)] × Θ(n,j) × (1+o(1)),
Θ(n,j) = cosh(z) exp(−9 z²/(8j)).
```
For j=o(sqrt(n)) the exponential factor tends to one, and in this range omitting it gives relative error O(j²/n). The number of fully mismatched three-orbits, given this marked triangle and exact edit count, is asymptotically Poisson(z) conditioned even in total variation, with an O(j²/n) bound for j=o(sqrt(n)). When B=0 there are no fully mismatched three-orbits and Θ=1. For four uniform nonneutral colors z=(2/9)j^(3/2)/sqrt(N−j); at j∼β sqrt(n) the additional factor tends to exp(−β²/18).

## Why the extra factor is exact

The triangle has N independent length-three orbits and a factor q_3+A x²+B x³ per orbit. To make 2j edits with 2l fully mismatched orbits one needs j−3l two-mismatch orbits. Relative to the l=0 term the exact coefficient is
```
(j)_(3l) × (N−j)!/(N−j+l)! × c^l/(2l)!,
```
where (j)_r is a falling factorial. Relative to the unnormalized even-Poisson weight z^(2l)/(2l)!, its multiplier is
```
G_l=prod_(i=0)^(3l−1)(1−i/j) × prod_(r=1)^l [1+r/(N−j)]^(−1)
```
for 3l≤j, and zero otherwise. Thus the full multiplier is cosh(z) E[G_L] with 2L drawn from Poisson(z) conditioned even.

For the smaller window, 1−G_l≤C[l²/j+l²/(N−j)] by summing the individual factors' deficits (the bound also covers the truncated tail). Since E L²=(z²+z tanh z)/4≤z²/2, this gives 1−E G_L=O(j²/n), with the same bound for total-variation tilt. For the larger window j=O(sqrt(n)), z=O(sqrt(j)). If j diverges, L=O_P(sqrt(j)) and (L²−z²/4)/j→0 in probability. The latter follows from E[(2L−z)²]=O(z+1), using the exact even-Poisson moments. Expanding log G_L on this tight window gives −9L²/(2j)+o_P(1): the cubic remainder is O_P(L³/j²), and the rising-factor correction is O_P(L²/(N−j)). Therefore G_L−exp(−9z²/(8j))→0 in L¹ by boundedness. The comparison constant is bounded away from zero in this window, so the same argument proves total variation o(1) after normalization. Bounded j follows from the smaller-window estimate. No Gaussian approximation of the correction weights is being assumed.

## Effect on the rare-neutral carrier mix

Use the compact-bias moments as in [the two-edit crossover](https://github.com/eliottcassidy2000/math/blob/65f61ee5a8c21a6f8d6b5a41ed9c783cb2adc68b). The neutral single swap has mass proportional to η choose(N,j)(1−q_2)^j q_2^(N−j). Therefore the exact new swap/triangle balance scale, up to relative o(1), is
```
η_* = (N/3) [A/(1−q_2)]^j (q_3/q_2)^(N−j) Θ(n,j).
```
If η/η_*→L and j→∞ with j=O(sqrt(n)), their conditional odds are L:1, and double swaps vanish. Relative to the same biased palette at j=1, the balance scale is multiplied by
```
[A q_2/((1−q_2)q_3)]^(j−1) Θ(n,j) × (1+o(1)).
```
At uniformity the base in brackets is 3. This recovers the 3^(j−1) scale below the cubic-root window and specifies its correction at and above it.

For completeness, compare the leading double-swap mass with the triangle. The ratio is asymptotic to
```
[3j/(4A)] [2(1−q_2)q_2/A]^(j−1)
    × (q_2²/q_3)^(N−j) × exp(j²/(4n)) / Θ(n,j).
```
The exp(j²/(4n)) factor is from the two binomial coefficients, by expanding their falling factorials to second order. Near uniformity the bracket base is close to 2/3. Away from it q_2²/q_3 is bounded below one. Thus for growing j this ratio tends to zero on the whole compact palette. At η=O(η_*) neutrality remains exponentially rare, so replacing the full moments by the q_i changes the formulas by o(1), including z (its square root is linear in B). The outside exception and overlap bounds from the fixed-count calculation still apply: the removed O(j) outsiders and the disagreement choices cost only n^O(j)=exp(o(n)), and there is a uniform exponential gap for other equality partitions. In the large-support orbit count, dropping 2j forest constraints has the same subexponential cost. Hence the carrier comparison applies to event probabilities, not just expected counts.

No claim for j≫sqrt(n), a growing palette, a palette degenerating toward the simplex boundary, or an asymmetric reversal law.

## Replay

680 exact coefficient checks and direct log-weight comparisons at the cubic- and square-root windows.

```js
const conv=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;};
function choose(n,k){if(k<0||k>n)return 0n;let p=1n;for(let j=1;j<=k;j++)p=p*BigInt(n-j+1)/BigInt(j);return p;}
let checks=0;
for(const [s,a,b] of [[1n,9n,6n],[2n,5n,1n],[1n,3n,0n],[4n,2n,9n]]){
 let f=[1n];
 for(let N=1;N<=17;N++){
  f=conv(f,[s,0n,a,b]);
  for(let j=0;j<=N;j++){
   let r=0n;
   for(let l=0;l<=Math.floor(j/3);l++){
    r+=choose(N,j-l)*choose(j-l,2*l)*s**BigInt(N-j+l)*a**BigInt(j-3*l)*b**BigInt(2*l);
   }
   if(r!==f[2*j])throw Error("coefficient");
   checks++;
  }
 }
}
const plus=(a,b)=>Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
const lc=z=>z+Math.log1p(Math.exp(-2*z))-Math.log(2);
function test(n,j,c){
 const N=n-2;
 let r=0,sum=0;
 for(let l=0;3*l+3<=j;l++){
  r+=Math.log(c)+[0,1,2].reduce((s,i)=>s+Math.log(j-3*l-i),0)
   -Math.log(N-j+l+1)-Math.log(2*l+1)-Math.log(2*l+2);
  sum=plus(sum,r);
 }
 const z=Math.sqrt(c*j**3/(N-j));
 return {n,j,z,rawLogRatio:sum-lc(z),correctedLogRatio:sum-lc(z)+9*z*z/(8*j)};
}
const c=4/81;
const cube=[10**4,10**6,10**8].map(n=>test(n,Math.round(2*n**(1/3)),c));
const root=[10**4,10**6,10**8].map(n=>test(n,Math.round(2*Math.sqrt(n)),c));
if(Math.abs(root[2].rawLogRatio+2/9)>.006||Math.abs(root[2].correctedLogRatio)>.006)throw Error("sqrt crossover");
console.log({checks,cube,root});
```
