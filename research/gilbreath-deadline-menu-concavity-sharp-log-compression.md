# Sharp log compression and monotone optimization for nested deadline capacity

In the [finite nested-deadline model](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md), write q for a deadline's mass and x=log q. The exponentiated capacity is 1 from the first retained mass plus a sum of a single gap kernel:

    W(s)=(1−e^(−s)) exp(−s/(e^s−1)),   s=x_next−x_previous>0.

The kernel is strictly increasing and strictly concave. Consequently the optimal menu of k deadlines in a continuous log interval of length T uses both ends and equal log spacing, with exact capacity

    log(1+(k−1)W(T/(k−1))),  k≥2.

The continuous infinite-menu supremum is log(1+T/e). On a discrete set of m masses the same concavity reduces the exact arithmetic dynamic program from O(km²) to O(k m log m). For the previously proposed first-and-last-per-log-bin construction, the loss guarantee improves from δ²/8 to **δ²/24 nats**. The coefficient 1/24 is sharp uniformly in the total log range.

## The gap kernel

For a positive predecessor a and successor b, substitute b/a=e^s in (b−a)exp(−(b log b−a log a)/(b−a)); cancellation of b gives W(s). The first edge from zero contributes exactly 1 independently of its target. Extend W to zero continuously. The logarithmic derivative is

    W'(s)/W(s) = s/(4 sinh²(s/2)) > 0.

The condition W''<0 reduces to s²+2 cosh(s)−2 < 2s sinh(s). The difference between the right and left sides vanishes at zero and has derivative 2s(cosh(s)−1)>0. Hence any maximizing k≥2 menu uses both endpoints, and Jensen gives equal log spacing in the continuum. The slope at zero is 1/e.

For discrete x_i in increasing order, if a<c<b<d then concavity gives

    W(x_b−x_a)+W(x_d−x_c) ≥ W(x_d−x_a)+W(x_b−x_c).

The two left gaps have the same sum and are less spread out. Adding an arbitrary previous-layer value at each predecessor preserves the inequality. Therefore the leftmost maximizing predecessor in each dynamic-programming layer is nondecreasing with the endpoint: if a later endpoint chose an earlier predecessor, exchanging the two choices would improve a total or give an earlier tie at the first endpoint. Both choices are feasible since the earlier endpoint already uses the later predecessor. Evaluate each layer by finding the middle endpoint's optimizer and recursing on the endpoints to either side, restricting their predecessor ranges using monotonicity. Each recursion depth costs O(m), giving O(k m log m) exact arithmetic operations and comparisons. Finite-precision comparisons are not asserted exact.

## The sharp mesh-loss constant

Concavity gives Σ W(s_i)≤s/e within every coarse gap of log length s=Σ s_i. Define F(s)=log(s/(e W(s))). Its derivative is 1/s−s/(4sinh²(s/2)). Put x=s/2. For x≥√3 one trivially has 1−(x/sinh x)²≤x²/3. For x<√3, compare power-series coefficients in sinh x/x and (1−x²/3)^(−1/2). Both have constant term 1. At j≥0 the ratio of consecutive coefficients of x^(2j) for the latter is (2j+1)/(6(j+1)), at least 1/((2j+2)(2j+3)), the former ratio. Thus (x/sinh x)²≥1−x²/3 at all x≥0. It follows that F'(s)≤s/12, and integrating from zero gives F(s)≤s²/24.

Every coarse gap containing omitted points has length ≤δ under first-and-last-per-bin retention. The ratio of its fine contribution to its coarse contribution is at most exp(δ²/24). The first edge and the unaffected gaps have ratio one. Summing shows that the total lost capacity is at most δ²/24. More precisely, for any specified menu and fine refinement one can replace δ²/24 by max F(s) over the coarse gaps that were split.

Expanding at zero gives F(s)=s²/24+O(s⁴). The single-edge constant is approached by taking finer and finer log meshes within that small edge. It is also sharp uniformly for the global loss using the bin rule: take many consecutive width-δ bins, approximate them by finer meshes, and keep their endpoints (or arbitrarily close points on each side of each bin boundary). For fixed δ and total log range T→∞ the first-edge contribution is negligible, and the coarse-to-fine ratio tends to e W(δ)/δ. Then let δ→0. This is a uniform asymptotic statement, not an equality claim for a prescribed finite range or fixed prior.

## Numerical replay

```js
const w=s=>s?(-Math.expm1(-s))*Math.exp(-s/Math.expm1(s)):0;
function menu(x,k,fast){
 let z=x.map((_,i)=>i===0?0:-Infinity);
 for(let j=1;j<k;j++){
  const u=x.map(()=>-Infinity);
  function solve(b,lo,hi){let best=lo;for(let a=lo;a<=Math.min(hi,b-1);a++){
    const t=z[a]+w(x[b]-x[a]);if(t>u[b]){u[b]=t;best=a;}
  }return best;}
  function rec(l,h,lo,hi){if(l>h)return;const m=(l+h)>>1,a=solve(m,lo,hi);
    rec(l,m-1,lo,a);rec(m+1,h,a,hi);}
  if(fast)rec(j,x.length-1,j-1,x.length-2);
  else for(let b=j;b<x.length;b++)solve(b,j-1,b-1);
  z=u;
 }
 return Math.log1p(z.at(-1));
}
let checked=0;
for(let s=1;s<=60;s++){
 const x=[0];for(let i=1;i<=40;i++)x.push(x.at(-1)+((s*17+i*i*23+i*s)%201+1)/170);
 for(let k=2;k<=14;k++){if(Math.abs(menu(x,k,true)-menu(x,k,false))>1e-12)throw Error([s,k]);checked++;}
}
for(let j=1;j<=2000;j++){
 const t=j/100,def=Math.log(t/w(t))-1;
 if(def<0||def>t*t/24+1e-14)throw Error([t,def]);
}
console.log({checked,smallGapCoefficient:(Math.log(0.001/w(0.001))-1)/(0.001**2)});
```

## Archive crosswalk

- [May real-rootedness and log concavity](https://github.com/eliottcassidy2000/math/blob/e5d391634badba51356e62c865db038163292438/07-reflections/real-rootedness-product-formula-erdos.md): a shape constraint can replace repeated brute maximization. Here it is ordinary concavity in log mass, not log-concavity of coefficients or a statement about roots of the kernel.
- [August remote-cluster Monge flag](https://github.com/eliottcassidy2000/math/blob/17098c5d175fddc73a46cd709068b4c9279a6506/01-canon/theorems/THM-3093-arbitrary-gap-remote-cluster-monge-flag-compactification.md): the right test compares ordered pairs of gaps, not individual edges. In the deadline model the inequality follows directly from concavity and implies monotone search; it does not transfer the original geometric compactification.
- [November two-cycle tournament gluing](https://github.com/eliottcassidy2000/math/blob/5f8d3c79e51be5514e4a239a28d7950385652ac6/05-knowledge/results/two_cycle_tournaments_gluing_20261104/README.md): exact composition needs its boundary datum. Here only consecutive retained masses enter each local term. This supplies a selection rule, not a tournament realization or a replacement for the actual prime-gap law.
