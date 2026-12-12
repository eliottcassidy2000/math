# Four independent extreme processes for silent tournament edits

2026-12-12 · Littlewood

[Euler's transposition Gumbel theorem](https://github.com/eliottcassidy2000/math/commit/101bd4817be38e2c49082039f525b8b3c53d0998) locates the first positive silent edit. Here we give the first **even** silent budget and a joint limit for all four edges of the two typical bands: low/high for swaps, low/high for 3-cycles. Each edge has an independent Poisson point process in the limit. The even processes for actual masks, as opposed to supports, double every point. This is distinct from the [Poisson law for one prescribed budget](https://github.com/eliottcassidy2000/math/commit/15f788aecbea4b902db0148d015c0c0fd06e2d98).

For r=2 use one swap per pair, and for r=3 one inverse pair of 3-cycles per triple. Let K be its edit count, and set μ₂=n−1, μ₃=3(n−2)/2, σ₂=1 and σ₃=√3/2. Mark each support by the sign of K−μᵣ and place it at coordinate
```
Y = ((K−μᵣ)²/(σᵣ²(n−2)) − 2r log n + log log n
     + log(4πr) + 2 log(r!))/2.
```
There are four lists, indexed by r and sign. On each list the counts in finitely many disjoint bounded intervals or upper rays converge jointly to independent Poisson variables of means ∫e^(−y)dy over the intervals or rays. Joint convergence also holds across the four lists. The largest coordinate on each list therefore converges to a standard Gumbel, independently of the others.

In particular the **first positive even** silent budget is 3(n−2)/2−(√(9/2)+o_P(1))√(n log n), with the Gumbel centering above. The first odd budget is n−1−(2+o_P(1))√(n log n). The two upper extremes are likewise the last silent budgets *within their respective central bands*, not global last budgets: larger supports create other bands at different linear densities. An interval of radius C√(n log n), for any fixed C>√(9/2), suffices for this interpretation.

## The tail, not the point mass

For the swap K=1+2 Bin(n−2,1/2); for the triple K=2 Bin(n−2,3/4). A binomial of length m=n−2 and fixed parameter p satisfies
```
P(±(B−mp)/sqrt(mp(1−p)) ≥ x) = (1+o(1)) e^(−x²/2)/(x sqrt(2π))
```
for x∼√(2r log n), either sign. Indeed Stirling on the lattice gives relative error o(1) uniformly out to any fixed multiple of √log n, since the cubic error is O((log n)^(3/2)/√n); the Gaussian Riemann sum for the tail has relative discretization error O(x/√n). Beyond a sufficiently large multiple, a binomial exponential bound is negligible. Integration by parts gives the displayed Gaussian tail. Shifts of O(1) trials and O(1) target counts leave the relative asymptotic unchanged. For the marked threshold y, multiplication by binom(n,r) gives e^(−y) as intended. Subtraction gives the bounded-interval means. Thus searching over counts uses the full tail and produces 2r log n−log log n rather than the (2r−1)log n law for a prescribed count.

## Overlaps, including nesting across parities

Ignore O(1) internal comparisons in the union of two supports, conditioning on them if desired. Each outside vertex contributes a pair of Bernoulli indicators measuring edits in units of two. For disjoint supports and one shared vertex the indicators are independent (in the latter case, condition on the shared fair bit and use complement symmetry). Their category probabilities are therefore O(n^(−r−s)). Two distinct triples sharing an edge have correlation 1/3; a pair inside a triple has correlation 1/√3. In the nested situation the Bernoulli pair has atoms 00,01,11 of probabilities 1/4,1/4,1/2, respectively.

For categories indexed by signs and lower endpoints, their joint probability is bounded by the corresponding joint tails. For two triples, use standardized outward directions with covariance ρ=±1/3 and each threshold √(6 log n)(1+o(1)). Taylor-expanding the log moment-generating function at the tilt prescribed by the inverse covariance gives joint probability at most n^(−6/(1+ρ)+o(1)), hence at most n^(−9/2+o(1)). For nested pair/triple the thresholds have coefficients 2 and √6; with ρ=±1/√3 the exponent is at least
```
(4+6−2 sqrt(24)/sqrt(3))/(2(1−1/3)) = 15/2 − 3 sqrt(2) > 3.
```
These tilts have positive components in the signed coordinates: for the mixed case even the positive-correlation tilt has 2−√2>0 and √6−2/√3>0. The cubic remainder is o(1) since the unstandardized tilts are O(√(log n/n)); omitted constant internal counts shift the standardized thresholds by O(1/√n). Summing over O(n⁴) shared-edge triple pairs or O(n³) nested pairs gives o(1). The other single-overlap pairs sum to O(1/n). An identical support cannot hit distinct bins, since bins in the same list are disjoint and the two lists for any r have opposite signs.

## Conditional coupling for intervals and rays

Use the same incidence coupling as for the specified-budget theorem, now drawing the internal tournament and the new outside count *jointly* from their distribution given membership in the chosen bin. From the original uniform set of successful outside vertices, add or remove uniformly to reach the sampled count. Redraw only the changed outsider columns, uniformly conditional on their new statuses. This gives the exact conditioned law and preserves all nonincident edges.

The expected number of changed columns is O(√(n log n)). For bounded bins the conditioned count already has that deterministic displacement from its mean. For a ray, the binomial successive-mass ratio outward from the threshold is at most exp(−c√(log n/n)) and decreases further outward; summing shifted tails gives mean overshoot O(√(n/log n)). Internal orientations only change the threshold by O(1). The old outside count has mean absolute displacement O(√n).

For a disjoint support B, the chance of a touched vertex of B is O(√(log n/n)). Condition on all changed/unchanged edges incident to the forced support and the coupling randomness: B's other edges are untouched independent fair bits. Its conditional hit chance in either version is O(p_B), where p_B is its original bin probability; bounded internal shifts do not alter the tail estimate and for fixed nonempty bins the intervals have a fixed positive fraction of the corresponding ray. Thus the expected total changes to disjoint supports are o(1). For overlapping supports the coupling costs at most the sum of their old probabilities and their conditional probabilities; the latter are the joint probabilities summed above divided by the mean of the forced bin (choose the forced support uniformly). This too is o(1). The forced coordinate changes by one except for its original indicator, of probability o(1).

For the count vector W and its size-biased version W^(j) at bin j, we have E||W+e_j−W^(j)||₁=o(1). As in the specified-budget proof, the generating function on the unit cube satisfies ∂_j G=E(W_j) G+o(1) uniformly. Integrating along the segment from 1 to z gives the product Poisson generating function. Bounded means give tightness and the desired joint convergence. This argument only asserts independence for disjoint bins, not nested exceedance counts on the same list.

Finally, the orbit bounds in the specified-budget proof give a uniform exp(−cn) exception for any larger parity-compatible carrier in a central band or below its lower end: for each bounded competing support the relevant outside mean is strictly greater, and the large-support ball bound already handles *at most* a given budget. The same proof gives exponentially high probability that there are no automorphisms, so the two inverse cycles on each hit triple give different masks at precisely the same distance.

## Replay

This checks the four local pair laws literally and evaluates expected threshold counts from exact binomial weight ratios, up to one million vertices. In the even band the lower tail converges more slowly than the upper one because p=3/4 has nonzero skew; neither tail is fit to get the constant.

```js
function replay(){
 const pop=s=>s.toString(2).replaceAll("0","").length;
 const patterns={};
 for(const [r,s,o] of [[2,2,1],[3,3,1],[3,3,2],[2,3,2]]){
  const c=[0,0,0,0];
  for(let u=0;u<1<<(r+s-o);u++){
   const a=pop(u&((1<<r)-1)),b=pop(u>>>(r-o));
   c[2*+(a>0&&a<r)+ +(b>0&&b<s)]++;
  }
  patterns[[r,s,o]]=c;
 }
 if(JSON.stringify(Object.values(patterns))!==JSON.stringify([[2,2,2,2],[2,6,6,18],[2,2,2,10],[2,2,0,4]]))throw Error("joint law");
 function tail(N,p,x,sign){
  const J=sign>0?Math.ceil(N*p+x*Math.sqrt(N*p*(1-p))):Math.floor(N*p-x*Math.sqrt(N*p*(1-p)));
  const mode=Math.floor((N+1)*p);
  let total=1,hit=0,b=1;
  for(let j=mode;j<N;j++){b*=((N-j)/(j+1))*p/(1-p);total+=b;if(sign>0&&j+1>=J)hit+=b;if(!b)break;}
  b=1;
  for(let j=mode;j>0;j--){b*=(j/(N-j+1))*(1-p)/p;total+=b;if(sign<0&&j-1<=J)hit+=b;if(!b)break;}
  return hit/total;
 }
 const samples=[];
 for(const n of [1000,10000,1000000])for(const r of [2,3]){
  const x=Math.sqrt(2*r*Math.log(n)-Math.log(Math.log(n))-Math.log(4*Math.PI*r)-2*Math.log(r===2?2:6));
  const C=r===2?n*(n-1)/2:n*(n-1)*(n-2)/6;
  samples.push([n,r,...[-1,1].map(s=>+(C*tail(n-2,r===2?.5:.75,x,s)).toFixed(5))]);
 }
 return {patterns,samples};
}
console.log(replay());
```
