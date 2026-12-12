# Growing a flat palette restores three-way silent-move coexistence

[Cauchy’s even-Poisson correction](cauchy_silent_palette_triangle_cosh_growing_even_budget_20261212.md) concerns a fixed palette, whereas [Ramanujan’s growing-palette balance](ramanujan_silent_palette_unbounded_colors_log_bias_crossover_20261212.md) uses two edits and requires unequal nonneutral weights. In the joint limit there is another option: **keep all nonneutral weights exactly equal**, let the edit count grow, and all three carriers can coexist with any prescribed positive limiting odds.

Fix θ>0 and desired odds u:1:d for single swap, triangle, double swap. Let j tend to infinity, choose an even p asymptotic to

    (4/(dj)) (3/2)^(j−1) cosh(sqrt(θ)),

and take n to be the nearest integer to j³(p−2)²/[27(p−1)θ]. On each unordered edge give one neutral state mass η and p reversal-paired states equal mass (1−η)/p. Set

    η = u cosh(sqrt(θ)) (3^(j−1)/p) n p^(−(n−3)).

Condition on a vertex relabeling differing from the original board on exactly 2j unordered edges. With probability 1−o(1) there is a unique carrier among the listed types, counting a triangle and its inverse together. Its limiting odds are u:1:d. Conditional on a triangle, the number of edge orbits with three changes tends to Poisson(sqrt(θ)) conditioned even. In particular, the balanced case has three probabilities 1/3 despite an unbounded flat palette. The scales are j~log(n)/log(3/2) and p of order n/(log n)³.

## Coefficient and carrier calculations

Write S_k for the unconditional power sums. The triangle has m=n−2 orbits of length three and polynomial (a+bz²+cz³)^m with a=S₃, b=3(S₂−S₃), c=1−3S₂+2S₃. The all-two-change contribution T₀ uses j such orbits. For 2l triple changes, the weight divided by T₀ is exactly

    (j)_(3l) / [(m−j+1)^(rising l) (2l)!] · (ac²/b³)^l.

The notation (j)_(3l) denotes a falling factorial. At flat weights without neutral mass, ac²/b³=(p−2)²/[27(p−1)]. At the prescribed η the relative change in this quantity, and in every nonzero power-sum factor raised to an exponent O(n+j), tends to zero: S_k=(1−η)^k p^(1−k)+η^k and even n p^k η tends to zero for each fixed k. Each fixed-l ratio tends to θ^l/(2l)!, and all ratios are dominated by C^l/(2l)! for some fixed C by bounding the falling factors by j, and the rising factors below by m−j+1. Summation gives T/T₀→cosh(sqrt(θ)) and the normalized even-Poisson law in total variation.

The [exact two-orbit and singleton coefficients](lagrange_silent_palette_even_edits_neutral_crossover_growing_budget_20261212.md) give, with λ=η/[n p^(−(n−3))],

    U/T₀ ∼ pλ / 3^(j−1),
    T₀/D ∼ [4(p−1)/p²] (3/2)^(j−1)/j.

For the first line divide C(n,2)η C(n−2,j)(1−S₂)^j S₂^(n−2−j) by C(n,3)C(n−2,j)b^j a^(n−2−j). In the second line the leading D term is 3C(n,4)(1−η)² C(2n−6,j−1)(1−S₂)^(j−1) S₂^(2n−5−j). The binomial ratio is asymptotic to n/[j 2^(j−1)] because j²/n→0. The omitted two-neutral term in D is relatively at most O(n p η²). This gives the stated odds after multiplying T₀ by the Poisson correction.

## Why expectations describe the conditioned event

T₀≥p^(−2n) eventually. For a permutation of bounded support, outside the support and at most 2j exceptional vertices, each equality link costs a factor at most 1/p for flat nonneutral weights, up to exp(o(1)) over O(n) links by the same power-sum estimate. Rank three or higher thus costs p^(−3n+O(j+1)) times at most n^O(j+1) choices. Two distinct carriers of rank two impose rank at least three unless they are the same triple with inverse orientations, already counted once. Intersections involving a single swap have rank at least two and require its internal singleton to be neutral independently of the outside constraints. Their total weight is at most η p^(−2n+O(j+1)) n^O(j+1)=o(T₀). For large support s, the [equality forest argument](ramanujan_silent_palette_unbounded_colors_log_bias_crossover_20261212.md) bounds the weight by S₂^(s(n−2)/8−j) for each choice of the permutation and edited links. Summing n^s choices and n^O(j) edit choices over s≥48 gives o(T₀): S₂∼1/p and j=O(log n). First and second Bonferroni terms therefore agree to o(T₀) in this joint limit. This is a relabeling-conditioned palette theorem, not a mixing result for an unweighted metagraph walk.

## Replay

The first 2,079 checks compare the formula to independent exact integer polynomial multiplication. The larger rows evaluate the limiting calibration with θ=u=d=1, not simulated rare-event samples. At j=192 the triangle factor is about 1.53189 (limit cosh(1)=1.54308), and the triangle/double and swap/triangle ratios are about .99275 and 1.00731.

```js
const c=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;};
let checks=0;
for(let m=3;m<=24;m++)for(const p of [2,4,6,8,12,24,100]){
  const b=3n*BigInt(p-1),d=BigInt((p-1)*(p-2)),dp=Array(2*m+1).fill(0n);dp[0]=1n;
  for(let i=0;i<m;i++)for(let k=2*m;k>=0;k--) dp[k]+= (k>=2?b*dp[k-2]:0n)+(k>=3?d*dp[k-3]:0n);
  for(let j=1;j<=m;j++){
    let r=0n;
    for(let l=0;3*l<=j;l++)r+=c(m,j-l)*c(j-l,2*l)*b**BigInt(j-3*l)*d**BigInt(2*l);
    if(r!==dp[2*j])throw Error([m,p,j]);checks++;
  }
}
const rows=[];
for(const j of [12,24,48,96,192]){
  const theta=1,F=Math.cosh(1),p=Math.max(4,2*Math.round(2*F*1.5**(j-1)/j)); 
  const n=Math.round(j**3*(p-2)**2/(27*(p-1)*theta)), m=n-2;
  let ratio=1,total=1;
  for(let l=0;3*(l+1)<=j;l++){
    ratio*= (j-3*l)*(j-3*l-1)*(j-3*l-2)/((m-j+l+1)*(2*l+1)*(2*l+2))*((p-2)/(p-1))*((p-2)/27);
    total+=ratio;
  }
  const TD=4*(p-1)/p**2*1.5**(j-1)/j*total;
  rows.push({j,p,n,triangleFactor:total,triangleToDouble:TD,swapToTriangle:F/total});
}
console.log({checks,rows});
```
